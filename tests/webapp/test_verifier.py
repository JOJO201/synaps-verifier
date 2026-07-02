from __future__ import annotations

from webapp import config
from webapp.normalizer import build_packets, normalize_inputs, summarize_predictions
from webapp.schemas import DocumentEvidence, LiteratureBundle, LiteratureEvidence
from webapp.verifier import HeuristicVerifier, SafeVerifier


ALL_TOOLS = ["blast", "foldseek", "deepgose", "proteinfer", "protrek", "clean"]


def _packets(example_paths):
    records = normalize_inputs(
        selected_tools=ALL_TOOLS,
        ref_dir=config.REFERENCE_DIR,
        compiled_json=example_paths["compiled_json"],
        enzyme_ids_path=example_paths["enzyme_ids"],
    )
    return {packet.protein_id: packet for packet in build_packets(records, ALL_TOOLS)}


def test_cdg20170_is_high_confidence(example_paths):
    packet = _packets(example_paths)["CDG20170.1"]
    result = HeuristicVerifier().verify(packet)
    assert result.final_call == "3.1.21.10"
    assert result.status == "accepted"
    assert result.confidence == "high"
    assert result.curation_decision == "SEAL"
    assert result.biological_call_status == "sealed"
    assert result.evidence_tier == "homology_structure"
    assert result.reaction_check_status == "supported"
    assert result.reaction_evidence
    assert result.reaction_evidence[0].reaction_equations
    assert result.curation_route == "swissprot_similarity"
    assert result.decision_path
    assert any("final curation decision: seal" in item.lower() for item in result.decision_path)
    assert any("swiss-prot similarity" in item.lower() for item in result.passed_checks)
    assert any("structure check" in item.lower() for item in result.passed_checks)
    assert any("literature" in item.lower() for item in result.passed_checks)
    assert "blast" in " ".join(result.decisive_evidence).lower()
    assert "foldseek" in " ".join(result.decisive_evidence).lower()
    assert result.final_decision_summary
    assert result.final_decision_reason
    assert result.confidence_reason
    verdicts = {item.tool: item.tool_verdict for item in result.tool_verdicts}
    support_levels = {item.tool: item.tool_supports_final_call for item in result.tool_verdicts}
    assert verdicts["blast"] == "supportive"
    assert verdicts["foldseek"] == "supportive"
    assert support_levels["blast"] == "yes"
    assert support_levels["foldseek"] == "yes"


def test_spc06240_stays_conservative(example_paths):
    packet = _packets(example_paths)["SPC06240.1"]
    result = HeuristicVerifier().verify(packet)
    assert result.final_call in {"3.-.-.-", "enzyme_unspecified"}
    assert result.final_call_type in {"partial_ec", "enzyme_unspecified"}
    assert result.status == "uncertain"
    assert result.curation_decision == "REVIEW"
    assert result.biological_call_status == "candidate_proposed"
    assert result.evidence_tier == "broad_signal"
    assert result.curation_route in {"trembl_like_similarity", "weak_or_no_match"}
    assert result.decision_path
    assert any("specificity gate" in item.lower() for item in result.decision_path)
    assert any("full ec" in item.lower() for item in result.failed_checks)
    assert any("domain" in item.lower() for item in result.not_evaluated_checks)
    assert result.recommended_next_actions
    assert any("feedback" in item.lower() or "re-run verification" in item.lower() for item in result.recommended_next_actions)
    assert result.evidence_gaps
    assert len(result.specific_ec_candidates) >= 2
    assert all("." in item.ec_id and "-" not in item.ec_id for item in result.specific_ec_candidates)
    assert all(item.confidence == "low" for item in result.specific_ec_candidates)
    by_tool = {item.tool: item for item in result.tool_verdicts}
    assert by_tool["deepgose"].tool_verdict in {"generic", "supportive"}
    assert by_tool["deepgose"].tool_supports_final_call in {"partial", "yes"}
    assert by_tool["proteinfer"].tool_verdict != "supportive"
    assert by_tool["protrek"].tool_verdict in {"generic", "conflicting", "insufficient"}


def test_gam14417_model_only_full_ec_is_candidate_proposed(example_paths):
    packet = _packets(example_paths)["GAM14417.1"]
    result = HeuristicVerifier().verify(packet)
    assert result.final_call == "6.3.1.14"
    assert result.final_call_type == "full_ec"
    assert result.status == "uncertain"
    assert result.curation_decision == "REVIEW"
    assert result.biological_call_status == "candidate_proposed"
    assert result.evidence_tier == "model_only"
    assert result.reaction_check_status == "not_evaluated"
    assert "reaction-level confirmation" in result.reaction_check_reason.lower()
    assert any("reaction-level" in gap.lower() for gap in result.evidence_gaps)
    assert any("ml/plm only" in item.lower() for item in result.decision_path)
    assert any("candidate remains review" in item.lower() for item in result.decision_path)
    assert result.specific_ec_candidates
    assert result.specific_ec_candidates[0].ec_id == "6.3.1.14"


def test_active_site_conflict_blocks_seal(example_paths):
    base_packet = _packets(example_paths)["CDG20170.1"]
    active_site_prediction = {
        "tool": "active_site_check",
        "followup_source": "uniprot_active_site_conservation",
        "active_site_motifs": ["Active site 42 D->A (mismatch)"],
        "catalytic_residue_hints": ["Active site 42 D->A (mismatch)"],
        "reaction_evidence": {
            "ec_id": "3.1.21.10",
            "active_site_motifs": ["Active site 42 D->A (mismatch)"],
            "catalytic_residue_hints": ["Active site 42 D->A (mismatch)"],
            "support_types": ["context_only"],
            "evidence_source": "UniProt features for Q00002",
            "evidence_summary": "Active-site conservation against Q00002: 0 exact, 0 conservative, 1 mismatched, 0 unmapped 0 outside alignment site(s); score=0.0.",
        },
        "domain_evidence": {
            "source": "UniProt features for Q00002",
            "domain_name": "active-site conservation",
            "evidence_type": "catalytic_residue",
            "active_site_motifs": ["Active site 42 D->A (mismatch)"],
            "catalytic_residue_hints": ["Active site 42 D->A (mismatch)"],
            "supports_final_call": "no",
            "evidence_summary": "Active-site conservation against Q00002: mismatch at catalytic residue.",
        },
    }
    predictions = [
        dict(prediction)
        for tool_predictions in base_packet.tool_predictions.values()
        for prediction in tool_predictions
    ] + [active_site_prediction]
    summaries = summarize_predictions(predictions)
    packet = base_packet.model_copy(
        update={
            "selected_tools": [*base_packet.selected_tools, "active_site_check"],
            "tool_predictions": {
                summary["tool"]: summary["predictions"] for summary in summaries
            },
            "tool_summaries": summaries,
        }
    )

    result = HeuristicVerifier().verify(packet)

    assert result.curation_decision == "REVIEW"
    assert result.biological_call_status == "candidate_proposed"
    assert any("active-site conservation check failed" in item.lower() for item in result.failed_checks)
    assert any("active-site gate" in item.lower() and "do not currently match" in item.lower() for item in result.decision_path)


def test_weak_case_contains_non_supportive_verdict(example_paths):
    packet = _packets(example_paths)["CAQ69319.1"]
    result = HeuristicVerifier().verify(packet)
    verdicts = {item.tool_verdict for item in result.tool_verdicts}
    assert {"generic", "conflicting"} & verdicts
    assert result.final_decision_summary
    assert result.literature_reason


def test_cdg20170_with_abstracts_is_marked_abstract_backed(example_paths):
    packet = _packets(example_paths)["CDG20170.1"]
    literature = LiteratureBundle(
        queries=["crossover junction DNA endonuclease activity"],
        evidence=[
            LiteratureEvidence(
                title="Resolving Holliday junctions during recombination",
                url="https://pubmed.ncbi.nlm.nih.gov/12345678/",
                source="pubmed",
                evidence_type="abstract",
                abstract_text="Crossover junction endonuclease activity resolves Holliday junction intermediates during DNA repair and CRISPR-associated recombination.",
                abstract_excerpt="Crossover junction endonuclease activity resolves Holliday junction intermediates during DNA repair.",
                query_used="crossover junction DNA endonuclease activity",
            )
        ],
    )
    result = HeuristicVerifier().verify(packet, literature)
    assert result.literature_support_level == "abstract-backed"
    assert "abstract-backed" in result.abstract_support_summary.lower()
    assert result.literature_evidence


def test_cdg20170_with_document_context_still_seals(example_paths):
    packet = _packets(example_paths)["CDG20170.1"]
    documents = [
        DocumentEvidence(
            title="Resolvase family documentation",
            url="https://www.uniprot.org/uniprotkb/P00000/entry",
            source="uniprot",
            document_type="curated_page",
            query_used="junction endonuclease resolvase",
            conclusion_excerpt="Members of this family act as crossover junction endonucleases/resolvases.",
            function_claim="Members of this family act as crossover junction endonucleases/resolvases.",
            support_level="broad_context",
        )
    ]
    result = HeuristicVerifier().verify(packet, LiteratureBundle(), documents)
    assert result.curation_decision == "SEAL"
    assert result.document_evidence
    assert "document" in result.document_support_summary.lower()
    assert any("document conclusion" in item.lower() for item in result.passed_checks)


def test_spc06240_with_family_level_abstract_stays_broad(example_paths):
    packet = _packets(example_paths)["SPC06240.1"]
    literature = LiteratureBundle(
        queries=["Alpha/Beta hydrolase family Cupriavidus oxalaticus"],
        evidence=[
            LiteratureEvidence(
                title="Alpha/Beta hydrolase fold enzymes",
                url="https://europepmc.org/article/MED/23456789",
                source="europepmc",
                evidence_type="abstract",
                abstract_text="Alpha/Beta hydrolase fold proteins often function as hydrolases, but substrate specificity varies across family members.",
                abstract_excerpt="Alpha/Beta hydrolase fold proteins often function as hydrolases, but substrate specificity varies.",
                query_used="Alpha/Beta hydrolase family Cupriavidus oxalaticus",
            )
        ],
    )
    result = HeuristicVerifier().verify(packet, literature)
    assert result.final_call in {"3.-.-.-", "enzyme_unspecified"}
    assert result.literature_support_level == "abstract-backed"
    assert result.abstract_gaps
    assert any("specific full ec" in gap.lower() for gap in result.abstract_gaps)


def test_spc06240_with_family_document_stays_review(example_paths):
    packet = _packets(example_paths)["SPC06240.1"]
    documents = [
        DocumentEvidence(
            title="Alpha/Beta hydrolase family documentation",
            url="https://www.ebi.ac.uk/interpro/entry/InterPro/IPR000000/",
            source="interpro",
            document_type="curated_page",
            query_used="alpha beta hydrolase family function",
            conclusion_excerpt="Alpha/Beta hydrolase fold proteins often function as hydrolases, but substrate specificity varies.",
            function_claim="Alpha/Beta hydrolase fold proteins often function as hydrolases, but substrate specificity varies.",
            support_level="broad_context",
        )
    ]
    result = HeuristicVerifier().verify(packet, LiteratureBundle(), documents)
    assert result.curation_decision == "REVIEW"
    assert result.final_call in {"3.-.-.-", "enzyme_unspecified"}
    assert result.document_gaps
    assert any("broad" in item.lower() for item in result.document_support_summary.split("."))


def test_openai_failure_preserves_heuristic_call(example_paths, monkeypatch):
    packet = _packets(example_paths)["CDG20170.1"]
    verifier = SafeVerifier(mode="mock")
    verifier.mode = "openai"

    class FailingVerifier:
        def verify(self, packet, literature_bundle, document_evidence=None):  # noqa: ANN001
            raise RuntimeError("simulated upstream failure")

    verifier.openai = FailingVerifier()
    result = verifier.verify(packet, LiteratureBundle())
    assert result.final_call == "3.1.21.10"
    assert result.status == "accepted"
    assert result.confidence == "high"
    assert result.curation_decision == "SEAL"
    assert "heuristic fallback" in result.verification_warning.lower()
    assert "simulated upstream failure" in result.verification_warning
