from __future__ import annotations

import json
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from typing import Any, Dict, List

from .cache import get_cached_literature, set_cached_literature
from .config import (
    LITERATURE_REQUEST_TIMEOUT_SECONDS,
    MAX_LITERATURE_ITEMS_PER_PROTEIN,
    NCBI_API_EMAIL,
    NCBI_API_TOOL,
)
from .schemas import LiteratureBundle, LiteratureEvidence, ProteinPacket


EUROPE_PMC_SEARCH_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
PUBMED_SEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
PUBMED_FETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
DEFAULT_USER_AGENT = "SYNAPS-Web-Verifier/1.0 (+https://github.com/HPower126/SYNAPS)"
GENERIC_DESCRIPTION_MARKERS = {
    "hypothetical protein",
    "conserved hypothetical protein",
    "uncharacterized protein",
    "protein of unknown function",
    "unknown function",
}
QUERY_STOPWORDS = {
    "activity",
    "annotation",
    "bacteria",
    "candidate",
    "catalysis",
    "catalytic",
    "conserved",
    "cupriavidus",
    "cytoplasm",
    "domain",
    "enzyme",
    "family",
    "function",
    "hypothetical",
    "multispecies",
    "oxalaticus",
    "protein",
    "unknown",
}
FUNCTION_MARKERS = {
    "endonuclease",
    "resolvase",
    "hydrolase",
    "transferase",
    "oxidoreductase",
    "dehydrogenase",
    "ligase",
    "lyase",
    "isomerase",
    "kinase",
    "phosphatase",
    "protease",
    "peptidase",
    "nuclease",
    "polymerase",
    "synthase",
    "synthetase",
    "catalytic",
    "substrate",
    "active site",
}


class AbstractLiteratureRetriever:
    def __init__(
        self,
        *,
        max_items: int = MAX_LITERATURE_ITEMS_PER_PROTEIN,
        timeout_seconds: int = LITERATURE_REQUEST_TIMEOUT_SECONDS,
        user_agent: str = DEFAULT_USER_AGENT,
    ) -> None:
        self.max_items = max_items
        self.timeout_seconds = timeout_seconds
        self.user_agent = user_agent

    def retrieve_literature(self, packet: ProteinPacket) -> LiteratureBundle:
        queries = build_literature_queries(packet)
        evidence: List[LiteratureEvidence] = []
        seen_urls: set[str] = set()

        for query in queries:
            if len(evidence) >= self.max_items:
                break
            for item in self._search_europe_pmc(query):
                if item.url in seen_urls:
                    continue
                seen_urls.add(item.url)
                evidence.append(item)
                if len(evidence) >= self.max_items:
                    break

        if not evidence:
            for query in queries:
                if len(evidence) >= self.max_items:
                    break
                for item in self._search_pubmed(query):
                    if item.url in seen_urls:
                        continue
                    seen_urls.add(item.url)
                    evidence.append(item)
                    if len(evidence) >= self.max_items:
                        break

        return LiteratureBundle(queries=queries, evidence=evidence[: self.max_items])

    def _search_europe_pmc(self, query: str) -> List[LiteratureEvidence]:
        payload = _http_get_json(
            EUROPE_PMC_SEARCH_URL,
            {
                "query": query,
                "format": "json",
                "resultType": "core",
                "pageSize": 5,
            },
            timeout_seconds=self.timeout_seconds,
            user_agent=self.user_agent,
        )
        results = payload.get("resultList", {}).get("result", [])
        evidence: List[LiteratureEvidence] = []
        for result in results:
            abstract_text = (result.get("abstractText") or "").strip()
            if not abstract_text:
                continue
            title = str(result.get("title") or "")
            if not _is_relevant_literature_text(query, f"{title} {abstract_text}"):
                continue
            article_source = str(result.get("source") or "MED")
            article_id = str(result.get("id") or result.get("pmid") or "").strip()
            if not article_id:
                continue
            evidence.append(
                LiteratureEvidence(
                    title=title or article_id,
                    url=_europe_pmc_article_url(article_source, article_id),
                    source="europepmc",
                    evidence_type="abstract",
                    abstract_text=abstract_text,
                    abstract_excerpt=_excerpt_text(abstract_text),
                    query_used=query,
                )
            )
        return evidence

    def _search_pubmed(self, query: str) -> List[LiteratureEvidence]:
        search_params: Dict[str, Any] = {
            "db": "pubmed",
            "term": query,
            "retmode": "json",
            "retmax": 5,
            "tool": NCBI_API_TOOL,
        }
        if NCBI_API_EMAIL:
            search_params["email"] = NCBI_API_EMAIL
        payload = _http_get_json(
            PUBMED_SEARCH_URL,
            search_params,
            timeout_seconds=self.timeout_seconds,
            user_agent=self.user_agent,
        )
        id_list = payload.get("esearchresult", {}).get("idlist", [])
        if not id_list:
            return []

        fetch_params: Dict[str, Any] = {
            "db": "pubmed",
            "id": ",".join(id_list),
            "retmode": "xml",
            "tool": NCBI_API_TOOL,
        }
        if NCBI_API_EMAIL:
            fetch_params["email"] = NCBI_API_EMAIL
        xml_text = _http_get_text(
            PUBMED_FETCH_URL,
            fetch_params,
            timeout_seconds=self.timeout_seconds,
            user_agent=self.user_agent,
        )
        return _parse_pubmed_xml(xml_text, query)


class SafeLiteratureRetriever:
    def __init__(self, mode: str = "mock") -> None:
        self.mode = mode
        self.retriever = AbstractLiteratureRetriever()

    def retrieve_literature(self, packet: ProteinPacket) -> LiteratureBundle:
        if self.mode != "openai":
            return LiteratureBundle(queries=build_literature_queries(packet), evidence=[])
        cached = get_cached_literature(packet)
        if cached is not None:
            return cached
        try:
            bundle = self.retriever.retrieve_literature(packet)
            set_cached_literature(packet, bundle)
            return bundle
        except Exception:  # noqa: BLE001
            return LiteratureBundle(queries=build_literature_queries(packet), evidence=[])


def build_literature_queries(packet: ProteinPacket) -> List[str]:
    species = _normalized_species(packet.species)
    candidate = next(
        (
            item
            for item in packet.candidate_calls
            if item not in {"not_an_enzyme", "enzyme_unspecified"}
        ),
        "",
    )
    informative_go = _informative_go_term(packet)
    homolog_hint = _homology_hint(packet)
    accession_hint = _top_hit_accession(packet)
    hit_title_hint = _top_hit_title(packet)
    reaction_hint = _reaction_hint(packet, candidate)
    domain_hint = _domain_hint(packet)
    description = packet.description.strip()

    query_candidates = [
        _join_query_parts(accession_hint, hit_title_hint, candidate),
        _join_query_parts(accession_hint, reaction_hint),
        _join_query_parts(reaction_hint, hit_title_hint, species),
        _join_query_parts(homolog_hint, candidate, species),
        _join_query_parts(domain_hint, candidate or informative_go, species),
        _join_query_parts(hit_title_hint, informative_go, species),
        _join_query_parts(_query_ready_description(description), candidate, informative_go, species),
        _join_query_parts(_query_ready_description(description), species),
    ]

    queries: List[str] = []
    seen = set()
    for query in query_candidates:
        compact = " ".join(query.split())
        if not compact or compact in seen or not _has_informative_query_terms(compact):
            continue
        seen.add(compact)
        queries.append(compact)
    return queries[:4]


def _top_hit_accession(packet: ProteinPacket) -> str:
    for tool_name in ("blast", "foldseek", "trembl_blast"):
        for prediction in packet.tool_predictions.get(tool_name, []):
            for key in ("uniprot_acc", "sseqid", "target", "hit_id"):
                accession = _extract_accession(prediction.get(key))
                if accession:
                    return accession
    for predictions in packet.tool_predictions.values():
        for prediction in predictions:
            for key in ("uniprot_acc", "sseqid", "target", "hit_id"):
                accession = _extract_accession(prediction.get(key))
                if accession:
                    return accession
    return ""


def _top_hit_title(packet: ProteinPacket) -> str:
    title_keys = (
        "hit_title",
        "theader",
        "target_description",
        "protein_name",
        "EC_description",
        "GO_name",
        "pfam_description",
        "interpro_description",
    )
    for tool_name in ("blast", "foldseek", "trembl_blast", "domain_check"):
        for prediction in packet.tool_predictions.get(tool_name, []):
            title = _clean_hit_title(next((prediction.get(key) for key in title_keys if prediction.get(key)), ""))
            if title:
                return title
    return ""


def _reaction_hint(packet: ProteinPacket, candidate: str) -> str:
    for predictions in packet.tool_predictions.values():
        for prediction in predictions:
            for key in ("Rhea_description", "reaction_equation", "EC_description"):
                value = str(prediction.get(key) or "").strip()
                if value and not _looks_generic_reaction_text(value):
                    return _short_query_phrase(value)
            rhea_value = prediction.get("Rhea_ID")
            if rhea_value:
                rhea_id = rhea_value[0] if isinstance(rhea_value, list) else rhea_value
                return _join_query_parts(candidate, f"Rhea {rhea_id}")
            reaction_payload = prediction.get("reaction_evidence")
            if isinstance(reaction_payload, dict):
                equations = reaction_payload.get("reaction_equations") or []
                if equations:
                    return _short_query_phrase(str(equations[0]))
                rhea_ids = reaction_payload.get("rhea_ids") or []
                if rhea_ids:
                    return _join_query_parts(candidate, f"Rhea {rhea_ids[0]}")
    return candidate


def _informative_go_term(packet: ProteinPacket) -> str:
    for summary in packet.tool_summaries:
        for term in summary.get("top_go_terms", []):
            if any(marker in term.lower() for marker in ["hydrolase", "endonuclease", "oxidoreductase", "transferase", "ligase", "kinase", "phosphatase", "protease", "polymerase", "synthase", "synthetase", "activity"]):
                return term
    return ""


def _homology_hint(packet: ProteinPacket) -> str:
    for tool_name in ("blast", "foldseek"):
        for summary in packet.tool_summaries:
            if summary.get("tool") != tool_name:
                continue
            if summary.get("top_go_terms"):
                return summary["top_go_terms"][0]
            if summary.get("top_ec_terms"):
                return summary["top_ec_terms"][0]
            if summary.get("top_call") != "no_signal":
                return str(summary["top_call"])
    return ""


def _domain_hint(packet: ProteinPacket) -> str:
    for summary in packet.tool_summaries:
        pfam_terms = summary.get("top_pfam_terms", [])
        if pfam_terms:
            return pfam_terms[0]
    for predictions in packet.tool_predictions.values():
        for prediction in predictions:
            pfam_prediction = prediction.get("pfam_prediction")
            pfam_description = prediction.get("pfam_description")
            if pfam_prediction and pfam_description:
                return f"{pfam_prediction} ({pfam_description})"
            if pfam_prediction:
                return str(pfam_prediction)
            if pfam_description:
                return str(pfam_description)
            interpro_id = prediction.get("interpro_id")
            interpro_description = prediction.get("interpro_description")
            if interpro_id and interpro_description:
                return f"{interpro_id} ({interpro_description})"
            if interpro_id:
                return str(interpro_id)
            if interpro_description:
                return str(interpro_description)
    return ""


def _extract_accession(value: Any) -> str:
    text = str(value or "")
    match = re.search(r"(?:sp|tr)\|([^|]+)\|", text)
    if match:
        return match.group(1)
    match = re.search(r"AF-([A-Z0-9]+)-F\d+", text)
    if match:
        return match.group(1)
    if re.fullmatch(r"[A-Z0-9]{6,10}(?:-\d+)?", text):
        return text.split("-")[0]
    return ""


def _clean_hit_title(value: Any) -> str:
    text = " ".join(str(value or "").split())
    if not text:
        return ""
    text = re.sub(r"^AF-[A-Z0-9]+-F\d+-model_v\d+\s*", "", text)
    text = re.sub(r"\bOS=.*$", "", text).strip()
    lowered = text.lower()
    if any(marker in lowered for marker in GENERIC_DESCRIPTION_MARKERS):
        return ""
    return _short_query_phrase(text)


def _short_query_phrase(value: str, max_words: int = 10) -> str:
    words = [word.strip(" ,;:.()[]{}") for word in value.split() if word.strip(" ,;:.()[]{}")]
    return " ".join(words[:max_words])


def _looks_generic_reaction_text(value: str) -> bool:
    lowered = value.lower()
    return lowered in {"0.0.0.0", "none", "unknown"} or "hypothetical" in lowered


def _query_ready_description(description: str) -> str:
    lowered = description.lower()
    for marker in GENERIC_DESCRIPTION_MARKERS:
        if marker in lowered:
            return ""
    return description


def _normalized_species(species: str) -> str:
    compact = species.strip()
    if not compact or compact.lower() == "multispecies":
        return ""
    return compact


def _join_query_parts(*parts: str) -> str:
    return " ".join(part.strip() for part in parts if part and part.strip())


def _europe_pmc_article_url(source: str, article_id: str) -> str:
    return f"https://europepmc.org/article/{source}/{article_id}"


def _parse_pubmed_xml(xml_text: str, query: str) -> List[LiteratureEvidence]:
    root = ET.fromstring(xml_text)
    evidence: List[LiteratureEvidence] = []
    for article in root.findall(".//PubmedArticle"):
        pmid = article.findtext(".//PMID", default="").strip()
        title = " ".join(article.findtext(".//ArticleTitle", default="").split())
        abstract_parts = [
            " ".join("".join(node.itertext()).split())
            for node in article.findall(".//Abstract/AbstractText")
            if "".join(node.itertext()).strip()
        ]
        abstract_text = " ".join(part for part in abstract_parts if part).strip()
        if not pmid or not abstract_text:
            continue
        if not _is_relevant_literature_text(query, f"{title} {abstract_text}"):
            continue
        evidence.append(
            LiteratureEvidence(
                title=title or pmid,
                url=f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                source="pubmed",
                evidence_type="abstract",
                abstract_text=abstract_text,
                abstract_excerpt=_excerpt_text(abstract_text),
                query_used=query,
            )
        )
    return evidence


def _excerpt_text(text: str, max_length: int = 360) -> str:
    compact = " ".join(text.split())
    if len(compact) <= max_length:
        return compact
    truncated = compact[: max_length - 3].rsplit(" ", 1)[0].strip()
    return f"{truncated}..."


def _has_informative_query_terms(query: str) -> bool:
    return bool(_informative_query_terms(query))


def _is_relevant_literature_text(query: str, text: str) -> bool:
    terms = _informative_query_terms(query)
    lowered_text = text.lower()
    if _query_has_ec_or_reaction_hint(query) and any(
        marker in lowered_text for marker in FUNCTION_MARKERS
    ):
        return True
    if not terms:
        return False
    return any(term in lowered_text for term in terms)


def _informative_query_terms(query: str) -> List[str]:
    terms: List[str] = []
    for token in re.findall(r"[A-Za-z][A-Za-z0-9-]{4,}", query.lower()):
        if token in QUERY_STOPWORDS:
            continue
        if token.startswith("go"):
            continue
        if re.fullmatch(r"ec[-_]?[0-9-]+", token):
            continue
        terms.append(token)
    return terms


def _query_has_ec_or_reaction_hint(query: str) -> bool:
    lowered = query.lower()
    return bool(re.search(r"\b\d+\.\d+\.\d+\.\d+\b", query)) or "rhea" in lowered


def _http_get_json(
    url: str,
    params: Dict[str, Any],
    *,
    timeout_seconds: int,
    user_agent: str,
) -> Dict[str, Any]:
    request = urllib.request.Request(
        f"{url}?{urllib.parse.urlencode(params)}",
        headers={"User-Agent": user_agent, "Accept": "application/json"},
    )
    with urllib.request.urlopen(request, timeout=timeout_seconds) as response:
        return json.loads(response.read().decode("utf-8"))


def _http_get_text(
    url: str,
    params: Dict[str, Any],
    *,
    timeout_seconds: int,
    user_agent: str,
) -> str:
    request = urllib.request.Request(
        f"{url}?{urllib.parse.urlencode(params)}",
        headers={"User-Agent": user_agent, "Accept": "application/xml,text/xml;q=0.9,*/*;q=0.8"},
    )
    with urllib.request.urlopen(request, timeout=timeout_seconds) as response:
        return response.read().decode("utf-8")
