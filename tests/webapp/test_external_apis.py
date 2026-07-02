from __future__ import annotations

from webapp.external_apis import (
    run_interpro_api_lookup,
    run_rhea_reaction_api_check,
    run_scanprosite_api_scan,
)
from webapp.schemas import ProteinPacket, VerificationResult


def _packet() -> ProteinPacket:
    return ProteinPacket(
        protein_id="P1",
        species="Bacteria",
        description="candidate enzyme",
        protein_length=20,
        selected_tools=["blast"],
        candidate_calls=["6.3.5.3", "not_an_enzyme"],
        tool_predictions={
            "blast": [
                {
                    "tool": "blast",
                    "uniprot_acc": "P12345",
                    "EC_ID": "6.3.5.3",
                    "EC_name": "phosphoribosylformylglycinamidine synthase",
                    "GO_term": "GO:0004642",
                    "pident": 80,
                    "qcovs": 95,
                }
            ]
        },
        tool_summaries=[
            {
                "tool": "blast",
                "top_call": "6.3.5.3",
                "top_ec_terms": ["6.3.5.3"],
                "top_go_terms": ["GO:0004642"],
                "summary_metrics": {"pident": 80, "qcovs": 95},
                "predictions": [
                    {
                        "tool": "blast",
                        "uniprot_acc": "P12345",
                        "EC_ID": "6.3.5.3",
                        "EC_name": "phosphoribosylformylglycinamidine synthase",
                        "GO_term": "GO:0004642",
                        "pident": 80,
                        "qcovs": 95,
                    }
                ],
            }
        ],
    )


def _result() -> VerificationResult:
    return VerificationResult(
        protein_id="P1",
        final_call="6.3.5.3",
        final_call_type="full_ec",
        status="uncertain",
        confidence="medium",
        overall_rationale="review",
        literature_summary="",
        curation_decision="REVIEW",
        evidence_tier="model_only",
    )


def test_rhea_api_result_adds_reaction_evidence(tmp_path, monkeypatch):
    monkeypatch.setattr(
        "webapp.external_apis._fetch_rhea_by_ec",
        lambda ec: [
            {
                "rhea_id": "17129",
                "equation": "A + ATP + H2O = B + ADP + phosphate",
                "chebi": "A;ATP;water;B;ADP;phosphate",
                "ec": "EC:6.3.5.3",
                "go": "GO:0004642 phosphoribosylformylglycinamidine synthase activity",
                "pubmed": "12345",
            }
        ],
    )

    result = run_rhea_reaction_api_check(
        packet=_packet(),
        result=_result(),
        output_dir=tmp_path / "rhea",
    )

    assert result.action.status == "succeeded"
    assert result.action.action_type == "rhea_reaction_api_check"
    assert result.predictions[0]["reaction_evidence"]["ec_id"] == "6.3.5.3"
    assert "17129" in result.evidence[0].rhea_ids


def test_interpro_api_result_adds_domain_evidence(tmp_path, monkeypatch):
    monkeypatch.setattr(
        "webapp.external_apis._fetch_interpro_entries",
        lambda accession: [
            {
                "metadata": {
                    "accession": "IPR000001",
                    "name": "Example catalytic domain",
                    "type": "domain",
                },
                "go_terms": [{"identifier": "GO:0004642"}],
                "proteins": [
                    {
                        "entry_protein_locations": [
                            {"fragments": [{"start": 2, "end": 18}]}
                        ]
                    }
                ],
            }
        ],
    )

    result = run_interpro_api_lookup(
        packet=_packet(),
        result=_result(),
        output_dir=tmp_path / "interpro",
    )

    assert result.action.status == "succeeded"
    assert result.predictions[0]["domain_evidence"]["domain_id"] == "IPR000001"
    assert result.evidence[0].evidence_type == "domain_signal"


def test_scanprosite_api_result_adds_motif_evidence(tmp_path, monkeypatch):
    mapping_file = tmp_path / "protein_ID_map.json"
    mapping_file.write_text('{"p1": ["P1", "candidate enzyme", "MABCDEFGHIJKLMNOP"]}')
    monkeypatch.setattr(
        "webapp.external_apis._fetch_scanprosite",
        lambda protein_id, sequence: {
            "matchset": [
                {
                    "signature_ac": "PS00001",
                    "signature_id": "EXAMPLE_SITE",
                    "start": 4,
                    "stop": 9,
                    "level_tag": "0",
                }
            ]
        },
    )

    result = run_scanprosite_api_scan(
        packet=_packet(),
        result=_result(),
        mapping_file=mapping_file,
        output_dir=tmp_path / "scanprosite",
    )

    assert result.action.status == "succeeded"
    assert result.predictions[0]["domain_evidence"]["domain_id"] == "PS00001"
    assert result.evidence[0].evidence_type == "active_site_motif"
