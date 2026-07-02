from __future__ import annotations

from webapp import config, literature
from webapp.literature import AbstractLiteratureRetriever
from webapp.normalizer import build_packets, normalize_inputs


ALL_TOOLS = ["blast", "foldseek", "deepgose", "proteinfer", "protrek", "clean"]


def _packet(example_paths, protein_id: str):
    records = normalize_inputs(
        selected_tools=ALL_TOOLS,
        ref_dir=config.REFERENCE_DIR,
        compiled_json=example_paths["compiled_json"],
        enzyme_ids_path=example_paths["enzyme_ids"],
    )
    packets = {packet.protein_id: packet for packet in build_packets(records, ALL_TOOLS, species="Cupriavidus oxalaticus")}
    return packets[protein_id]


def test_retriever_prefers_europe_pmc_abstracts(example_paths, monkeypatch):
    def fake_get_json(url, params, *, timeout_seconds, user_agent):
        if "europepmc" in url:
            return {
                "resultList": {
                    "result": [
                        {
                            "source": "MED",
                            "id": "12345678",
                            "title": "Junction endonucleases in DNA repair",
                            "abstractText": "Crossover junction endonucleases resolve recombination intermediates.",
                        }
                    ]
                }
            }
        raise AssertionError("PubMed search should not be called when Europe PMC already returns abstracts")

    monkeypatch.setattr(literature, "_http_get_json", fake_get_json)
    retriever = AbstractLiteratureRetriever(max_items=3)
    bundle = retriever.retrieve_literature(_packet(example_paths, "CDG20170.1"))
    assert bundle.evidence
    assert bundle.evidence[0].source == "europepmc"
    assert bundle.evidence[0].evidence_type == "abstract"


def test_retriever_falls_back_to_pubmed_when_europe_pmc_has_no_abstract(example_paths, monkeypatch):
    def fake_get_json(url, params, *, timeout_seconds, user_agent):
        if "europepmc" in url:
            return {"resultList": {"result": [{"source": "MED", "id": "111", "title": "No abstract article"}]}}
        return {"esearchresult": {"idlist": ["999999"]}}

    def fake_get_text(url, params, *, timeout_seconds, user_agent):
        return """
        <PubmedArticleSet>
          <PubmedArticle>
            <MedlineCitation>
              <PMID>999999</PMID>
              <Article>
                <ArticleTitle>Alpha/Beta hydrolase fold proteins</ArticleTitle>
                <Abstract>
                  <AbstractText>Alpha/Beta hydrolase fold proteins frequently act as hydrolases.</AbstractText>
                </Abstract>
              </Article>
            </MedlineCitation>
          </PubmedArticle>
        </PubmedArticleSet>
        """

    monkeypatch.setattr(literature, "_http_get_json", fake_get_json)
    monkeypatch.setattr(literature, "_http_get_text", fake_get_text)
    retriever = AbstractLiteratureRetriever(max_items=3)
    bundle = retriever.retrieve_literature(_packet(example_paths, "SPC06240.1"))
    assert bundle.evidence
    assert bundle.evidence[0].source == "pubmed"
    assert bundle.evidence[0].abstract_excerpt


def test_retriever_filters_irrelevant_generic_abstracts(example_paths, monkeypatch):
    def fake_get_json(url, params, *, timeout_seconds, user_agent):
        if "europepmc" in url:
            return {
                "resultList": {
                    "result": [
                        {
                            "source": "MED",
                            "id": "222222",
                            "title": "Value-based healthcare implementation",
                            "abstractText": "This healthcare policy study discusses stakeholder alignment and financing.",
                        }
                    ]
                }
            }
        return {"esearchresult": {"idlist": []}}

    monkeypatch.setattr(literature, "_http_get_json", fake_get_json)
    retriever = AbstractLiteratureRetriever(max_items=3)
    bundle = retriever.retrieve_literature(_packet(example_paths, "GAM14417.1"))
    assert bundle.evidence == []
