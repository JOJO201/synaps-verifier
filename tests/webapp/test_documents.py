from __future__ import annotations

from webapp.documents import DocumentRetriever, should_retrieve_documents
from webapp.normalizer import build_packets, normalize_inputs
from webapp import config
from webapp.verifier import HeuristicVerifier


ALL_TOOLS = ["blast", "foldseek", "deepgose", "proteinfer", "protrek", "clean"]


def _packet(example_paths, protein_id: str):
    records = normalize_inputs(
        selected_tools=ALL_TOOLS,
        ref_dir=config.REFERENCE_DIR,
        compiled_json=example_paths["compiled_json"],
        enzyme_ids_path=example_paths["enzyme_ids"],
    )
    return {packet.protein_id: packet for packet in build_packets(records, ALL_TOOLS)}[
        protein_id
    ]


def test_document_retrieval_only_triggers_for_review(example_paths):
    verifier = HeuristicVerifier()
    sealed = verifier.verify(_packet(example_paths, "CDG20170.1"))
    review = verifier.verify(_packet(example_paths, "SPC06240.1"))
    assert should_retrieve_documents(sealed) is False
    assert should_retrieve_documents(review) is True


def test_europe_pmc_document_payload_is_normalized(example_paths, monkeypatch):
    packet = _packet(example_paths, "SPC06240.1")
    preliminary = HeuristicVerifier().verify(packet)

    def fake_get_json(url, params, *, timeout_seconds, user_agent):  # noqa: ANN001
        if "europepmc" in url:
            return {
                "resultList": {
                    "result": [
                        {
                            "id": "123",
                            "source": "MED",
                            "title": "Alpha/Beta hydrolase fold enzymes",
                            "abstractText": "Alpha/Beta hydrolase fold proteins often function as hydrolases, but substrate specificity varies across family members.",
                        }
                    ]
                }
            }
        return {"results": []}

    monkeypatch.setattr("webapp.documents._http_get_json", fake_get_json)
    evidence = DocumentRetriever(max_items=1).retrieve_documents(packet, preliminary)
    assert len(evidence) == 1
    assert evidence[0].source == "europepmc"
    assert evidence[0].support_level == "broad_context"
    assert "hydrolase" in evidence[0].function_claim.lower()


def test_no_document_case_is_safe(example_paths, monkeypatch):
    packet = _packet(example_paths, "SPC06240.1")
    preliminary = HeuristicVerifier().verify(packet)

    def fake_get_json(url, params, *, timeout_seconds, user_agent):  # noqa: ANN001
        return {"resultList": {"result": []}, "results": []}

    monkeypatch.setattr("webapp.documents._http_get_json", fake_get_json)
    evidence = DocumentRetriever(max_items=1).retrieve_documents(packet, preliminary)
    result = HeuristicVerifier().verify(packet, document_evidence=evidence)
    assert evidence == []
    assert result.document_gaps


def test_wikipedia_document_payload_is_normalized(example_paths, monkeypatch):
    packet = _packet(example_paths, "GAM14417.1")
    preliminary = HeuristicVerifier().verify(packet)

    def fake_get_json(url, params, *, timeout_seconds, user_agent):  # noqa: ANN001
        if "europepmc" in url or "uniprot" in url:
            return {"resultList": {"result": []}, "results": []}
        if "interpro" in url:
            return {"metadata": {}}
        if "wikipedia" in url and params.get("list") == "search":
            return {
                "query": {
                    "search": [
                        {
                            "title": "Diphthamide",
                            "snippet": "Diphthamide biosynthesis involves diphthine ammonia ligase activity.",
                        }
                    ]
                }
            }
        if "wikipedia" in url:
            return {
                "query": {
                    "pages": {
                        "1": {
                            "extract": "Diphthamide biosynthesis involves diphthine ammonia ligase activity in the modification of elongation factor 2."
                        }
                    }
                }
            }
        return {}

    monkeypatch.setattr("webapp.documents._http_get_json", fake_get_json)
    evidence = DocumentRetriever(max_items=1).retrieve_documents(packet, preliminary)
    assert len(evidence) == 1
    assert evidence[0].source == "wikipedia"
    assert "diphthine" in evidence[0].function_claim.lower()
