from __future__ import annotations

import re
import urllib.parse
from typing import Any, Dict, List

from .cache import get_cached_documents, set_cached_documents
from .config import (
    LITERATURE_REQUEST_TIMEOUT_SECONDS,
    MAX_LITERATURE_ITEMS_PER_PROTEIN,
)
from .literature import (
    DEFAULT_USER_AGENT,
    EUROPE_PMC_SEARCH_URL,
    build_literature_queries,
    _excerpt_text,
    _http_get_json,
    _has_informative_query_terms,
    _is_relevant_literature_text,
    _reaction_hint,
    _top_hit_accession,
    _top_hit_title,
)
from .schemas import DocumentEvidence, ProteinPacket, VerificationResult


UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
INTERPRO_ENTRY_URL = "https://www.ebi.ac.uk/interpro/api/entry/{source}/{accession}/"
WIKIPEDIA_API_URL = "https://en.wikipedia.org/w/api.php"
DOMAIN_ID_RE = re.compile(r"\b(?P<id>PF\d{5}|IPR\d{6}|PS\d{5})\b")
FUNCTION_MARKERS = [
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
    "enzyme",
    "catalytic",
    "substrate",
    "active site",
    "function",
]


class DocumentRetriever:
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

    def retrieve_documents(
        self, packet: ProteinPacket, preliminary_result: VerificationResult
    ) -> List[DocumentEvidence]:
        if not should_retrieve_documents(preliminary_result):
            return []

        queries = build_document_queries(packet, preliminary_result)
        evidence: List[DocumentEvidence] = []
        seen_urls: set[str] = set()

        for query in queries:
            if len(evidence) >= self.max_items:
                break
            for item in self._search_europe_pmc_documents(query, packet, preliminary_result):
                if item.url in seen_urls:
                    continue
                seen_urls.add(item.url)
                evidence.append(item)
                if len(evidence) >= self.max_items:
                    break

        for query in queries:
            if len(evidence) >= self.max_items:
                break
            for item in self._search_uniprot_documents(query, packet, preliminary_result):
                if item.url in seen_urls:
                    continue
                seen_urls.add(item.url)
                evidence.append(item)
                if len(evidence) >= self.max_items:
                    break

        if len(evidence) < self.max_items:
            for item in self._search_curated_domain_documents(packet, preliminary_result):
                if item.url in seen_urls:
                    continue
                seen_urls.add(item.url)
                evidence.append(item)
                if len(evidence) >= self.max_items:
                    break

        for query in queries:
            if len(evidence) >= self.max_items:
                break
            for item in self._search_wikipedia_documents(query, packet, preliminary_result):
                if item.url in seen_urls:
                    continue
                seen_urls.add(item.url)
                evidence.append(item)
                if len(evidence) >= self.max_items:
                    break

        return evidence[: self.max_items]

    def _search_europe_pmc_documents(
        self,
        query: str,
        packet: ProteinPacket,
        preliminary_result: VerificationResult,
    ) -> List[DocumentEvidence]:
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
        evidence: List[DocumentEvidence] = []
        for result in results:
            text = str(result.get("abstractText") or "").strip()
            if not text:
                continue
            title = str(result.get("title") or "")
            if not _is_relevant_literature_text(query, f"{title} {text}"):
                continue
            article_source = str(result.get("source") or "MED")
            article_id = str(result.get("id") or result.get("pmid") or "").strip()
            if not article_id:
                continue
            claim = _extract_function_claim(text)
            if not claim:
                continue
            support_level = classify_document_support(
                preliminary_result.final_call,
                packet.candidate_calls,
                claim,
            )
            evidence.append(
                DocumentEvidence(
                    title=title or article_id,
                    url=f"https://europepmc.org/article/{article_source}/{article_id}",
                    source="europepmc",
                    document_type="metadata",
                    query_used=query,
                    conclusion_excerpt=_excerpt_text(claim),
                    function_claim=claim,
                    support_level=support_level,
                )
            )
        return evidence

    def _search_wikipedia_documents(
        self,
        query: str,
        packet: ProteinPacket,
        preliminary_result: VerificationResult,
    ) -> List[DocumentEvidence]:
        payload = _http_get_json(
            WIKIPEDIA_API_URL,
            {
                "action": "query",
                "list": "search",
                "srsearch": query,
                "format": "json",
                "srlimit": 3,
            },
            timeout_seconds=self.timeout_seconds,
            user_agent=self.user_agent,
        )
        evidence: List[DocumentEvidence] = []
        for result in payload.get("query", {}).get("search", []):
            title = str(result.get("title") or "").strip()
            if not title:
                continue
            snippet = _strip_html(str(result.get("snippet") or ""))
            page_payload = _http_get_json(
                WIKIPEDIA_API_URL,
                {
                    "action": "query",
                    "prop": "extracts",
                    "exintro": "1",
                    "explaintext": "1",
                    "format": "json",
                    "titles": title,
                },
                timeout_seconds=self.timeout_seconds,
                user_agent=self.user_agent,
            )
            text = _wikipedia_extract(page_payload) or snippet
            if not text or not _is_relevant_literature_text(query, f"{title} {text}"):
                continue
            claim = _extract_function_claim(text)
            if not claim:
                continue
            support_level = classify_document_support(
                preliminary_result.final_call,
                packet.candidate_calls,
                claim,
            )
            evidence.append(
                DocumentEvidence(
                    title=f"Wikipedia: {title}",
                    url=f"https://en.wikipedia.org/wiki/{urllib.parse.quote(title.replace(' ', '_'))}",
                    source="wikipedia",
                    document_type="snippet",
                    query_used=query,
                    conclusion_excerpt=_excerpt_text(claim),
                    function_claim=claim,
                    support_level=support_level,
                )
            )
        return evidence

    def _search_curated_domain_documents(
        self,
        packet: ProteinPacket,
        preliminary_result: VerificationResult,
    ) -> List[DocumentEvidence]:
        evidence: List[DocumentEvidence] = []
        for domain_id in _domain_ids(packet):
            source = _domain_source(domain_id)
            if not source:
                continue
            payload = _http_get_json(
                INTERPRO_ENTRY_URL.format(source=source, accession=domain_id),
                {},
                timeout_seconds=self.timeout_seconds,
                user_agent=self.user_agent,
            )
            metadata = payload.get("metadata", {})
            text = _metadata_text(metadata)
            claim = _extract_function_claim(text)
            if not claim:
                continue
            support_level = classify_document_support(
                preliminary_result.final_call,
                packet.candidate_calls,
                claim,
            )
            url_source = "pfam" if source == "pfam" else source
            evidence.append(
                DocumentEvidence(
                    title=str(metadata.get("name") or domain_id),
                    url=f"https://www.ebi.ac.uk/interpro/entry/{source.upper()}/{domain_id}/",
                    source=url_source,
                    document_type="curated_page",
                    query_used=domain_id,
                    conclusion_excerpt=_excerpt_text(claim),
                    function_claim=claim,
                    support_level=support_level,
                )
            )
        return evidence

    def _search_uniprot_documents(
        self,
        query: str,
        packet: ProteinPacket,
        preliminary_result: VerificationResult,
    ) -> List[DocumentEvidence]:
        payload = _http_get_json(
            UNIPROT_SEARCH_URL,
            {
                "query": query,
                "format": "json",
                "size": 3,
                "fields": "accession,protein_name,cc_function,cc_catalytic_activity,ec",
            },
            timeout_seconds=self.timeout_seconds,
            user_agent=self.user_agent,
        )
        evidence: List[DocumentEvidence] = []
        for result in payload.get("results", []):
            accession = str(result.get("primaryAccession") or "").strip()
            if not accession:
                continue
            title = _uniprot_title(result, accession)
            text = _uniprot_function_text(result)
            claim = _extract_function_claim(text)
            if not claim:
                continue
            support_level = classify_document_support(
                preliminary_result.final_call,
                packet.candidate_calls,
                claim,
            )
            evidence.append(
                DocumentEvidence(
                    title=title,
                    url=f"https://www.uniprot.org/uniprotkb/{accession}/entry",
                    source="uniprot",
                    document_type="curated_page",
                    query_used=query,
                    conclusion_excerpt=_excerpt_text(claim),
                    function_claim=claim,
                    support_level=support_level,
                )
            )
        return evidence


class SafeDocumentRetriever:
    def __init__(self, mode: str = "mock") -> None:
        self.mode = mode
        self.retriever = DocumentRetriever()

    def retrieve_documents(
        self, packet: ProteinPacket, preliminary_result: VerificationResult
    ) -> List[DocumentEvidence]:
        if self.mode != "openai":
            return []
        cached = get_cached_documents(packet, preliminary_result)
        if cached is not None:
            return cached
        try:
            evidence = self.retriever.retrieve_documents(packet, preliminary_result)
            set_cached_documents(packet, preliminary_result, evidence)
            return evidence
        except Exception:  # noqa: BLE001
            return []


def should_retrieve_documents(result: VerificationResult) -> bool:
    if result.curation_decision == "REVIEW":
        return True
    if result.status == "uncertain":
        return True
    if result.conflicting_evidence or result.abstract_conflicts:
        return True
    return any(item.tool_verdict == "conflicting" for item in result.tool_verdicts)


def build_document_queries(
    packet: ProteinPacket, preliminary_result: VerificationResult
) -> List[str]:
    base_queries = build_literature_queries(packet)
    selected_call = preliminary_result.final_call
    candidate = selected_call if selected_call not in {"not_an_enzyme", "enzyme_unspecified"} else ""
    function_hint = _function_hint(packet)
    domain_hint = _domain_hint(packet)
    accession_hint = _top_hit_accession(packet)
    hit_title_hint = _top_hit_title(packet)
    reaction_hint = _reaction_hint(packet, candidate)
    organism = packet.species if packet.species and packet.species != "multispecies" else ""

    query_candidates = [
        " ".join(part for part in [accession_hint, hit_title_hint, candidate] if part),
        " ".join(part for part in [reaction_hint, hit_title_hint, "function"] if part),
        " ".join(part for part in [domain_hint, reaction_hint, "active site"] if part),
        " ".join(part for part in [packet.description, candidate, organism] if part),
        " ".join(part for part in [function_hint, candidate, "function"] if part),
        " ".join(part for part in [domain_hint, candidate, "family function"] if part),
        " ".join(part for part in [candidate, function_hint, organism] if part),
        *base_queries,
    ]

    queries: List[str] = []
    seen: set[str] = set()
    for query in query_candidates:
        compact = " ".join(query.split())
        if not compact or compact in seen or not _has_informative_query_terms(compact):
            continue
        seen.add(compact)
        queries.append(compact)
    return queries[:4]


def classify_document_support(
    selected_call: str, candidate_calls: List[str], text: str
) -> str:
    lowered = text.lower()
    if not lowered:
        return "insufficient"
    if selected_call == "not_an_enzyme":
        if any(marker in lowered for marker in FUNCTION_MARKERS):
            return "conflicts"
        return "insufficient"
    if selected_call not in {"enzyme_unspecified"} and selected_call.lower() in lowered:
        return "supports"
    for candidate in candidate_calls:
        if candidate in {"not_an_enzyme", "enzyme_unspecified"}:
            continue
        if candidate.lower() in lowered:
            return "supports" if candidate == selected_call else "conflicts"
    if _contains_specific_function_language(lowered):
        return "broad_context"
    return "insufficient"


def _function_hint(packet: ProteinPacket) -> str:
    for summary in packet.tool_summaries:
        for key in ("top_go_terms", "top_ec_terms", "top_pfam_terms"):
            values = summary.get(key, [])
            if values:
                return str(values[0])
        top_call = summary.get("top_call")
        if top_call and top_call != "no_signal":
            return str(top_call)
    return ""


def _domain_hint(packet: ProteinPacket) -> str:
    for summary in packet.tool_summaries:
        values = summary.get("top_pfam_terms", [])
        if values:
            return str(values[0])
    return ""


def _domain_ids(packet: ProteinPacket) -> List[str]:
    values: List[str] = []
    for summary in packet.tool_summaries:
        for value in summary.get("top_pfam_terms", []):
            values.extend(match.group("id") for match in DOMAIN_ID_RE.finditer(str(value)))
    for predictions in packet.tool_predictions.values():
        for prediction in predictions:
            for key in ("pfam_prediction", "pfam_description", "interpro_id", "prosite_id"):
                value = prediction.get(key)
                if value:
                    values.extend(
                        match.group("id") for match in DOMAIN_ID_RE.finditer(str(value))
                    )
    seen: set[str] = set()
    unique: List[str] = []
    for value in values:
        if value in seen:
            continue
        seen.add(value)
        unique.append(value)
    return unique[:3]


def _domain_source(domain_id: str) -> str:
    if domain_id.startswith("PF"):
        return "pfam"
    if domain_id.startswith("IPR"):
        return "interpro"
    if domain_id.startswith("PS"):
        return "prosite"
    return ""


def _extract_function_claim(text: str) -> str:
    compact = " ".join(str(text or "").split())
    if not compact:
        return ""
    sentences = re.split(r"(?<=[.!?])\s+", compact)
    for sentence in sentences:
        lowered = sentence.lower()
        if any(marker in lowered for marker in FUNCTION_MARKERS):
            return sentence.strip()
    return sentences[0].strip() if sentences else compact


def _contains_specific_function_language(lowered_text: str) -> bool:
    return any(marker in lowered_text for marker in FUNCTION_MARKERS)


def _strip_html(text: str) -> str:
    return " ".join(re.sub(r"<[^>]+>", " ", text).split())


def _wikipedia_extract(payload: Dict[str, Any]) -> str:
    pages = payload.get("query", {}).get("pages", {})
    if not isinstance(pages, dict):
        return ""
    for page in pages.values():
        extract = page.get("extract") if isinstance(page, dict) else ""
        if extract:
            return str(extract)
    return ""


def _metadata_text(metadata: Dict[str, Any]) -> str:
    fragments: List[str] = []
    for key in ("name", "description", "abstract"):
        value = metadata.get(key)
        if isinstance(value, str):
            fragments.append(value)
        elif isinstance(value, list):
            fragments.extend(str(item) for item in value)
    return " ".join(fragments)


def _uniprot_title(result: Dict[str, Any], accession: str) -> str:
    description = result.get("proteinDescription", {})
    recommended = description.get("recommendedName", {})
    full_name = recommended.get("fullName", {})
    value = full_name.get("value")
    return str(value or accession)


def _uniprot_function_text(result: Dict[str, Any]) -> str:
    fragments: List[str] = []
    description = result.get("proteinDescription", {})
    recommended = description.get("recommendedName", {})
    if recommended.get("fullName", {}).get("value"):
        fragments.append(str(recommended["fullName"]["value"]))
    for ec_entry in recommended.get("ecNumbers", []) or []:
        if ec_entry.get("value"):
            fragments.append(f"EC {ec_entry['value']}")
    for comment in result.get("comments", []) or []:
        texts = comment.get("texts", [])
        for item in texts:
            if item.get("value"):
                fragments.append(str(item["value"]))
        reaction = comment.get("reaction", {})
        if reaction.get("name"):
            fragments.append(str(reaction["name"]))
        if reaction.get("ecNumber"):
            fragments.append(f"EC {reaction['ecNumber']}")
    return " ".join(fragments)
