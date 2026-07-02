from __future__ import annotations

from pathlib import Path

from webapp import config
from webapp.followup import LocalFollowUpRunner
from webapp.active_site import run_active_site_conservation_check
from webapp.local_tools import (
    check_blast_capability,
    check_foldseek_capability,
    check_trembl_capability,
)
from webapp.normalizer import build_packets, normalize_inputs
from webapp.schemas import LiteratureBundle, ProteinPacket, VerificationResult
from webapp.verifier import HeuristicVerifier, SafeVerifier


ALL_TOOLS = ["blast", "foldseek", "deepgose", "proteinfer", "protrek", "clean"]


def _example_packets(example_paths):
    records = normalize_inputs(
        selected_tools=ALL_TOOLS,
        ref_dir=config.REFERENCE_DIR,
        mapping_file=example_paths["mapping_file"],
        enzyme_ids_path=example_paths["enzyme_ids"],
        tool_files={tool: example_paths[tool] for tool in ALL_TOOLS},
        min_probabilities={
            "clean": 0.5,
            "deepgose": 0.5,
            "proteinfer": 0.5,
            "protrek": 0.5,
        },
    )
    return {packet.protein_id: packet for packet in build_packets(records, ALL_TOOLS)}


def test_followup_not_triggered_for_sealed_example(example_paths):
    packet = _example_packets(example_paths)["CDG20170.1"]
    initial = HeuristicVerifier().verify(packet)
    result = LocalFollowUpRunner({"input_mode": "example", "ref_dir": str(config.REFERENCE_DIR)}).run(
        packet=packet,
        initial_result=initial,
        verifier=SafeVerifier(mode="mock"),
        literature_bundle=LiteratureBundle(),
        document_evidence=[],
    )
    assert result.curation_decision == "SEAL"
    assert result.followup_triggered is False
    assert result.followup_decision_change == "not_triggered"
    assert not result.followup_actions


def test_active_site_conservation_check_maps_uniprot_features(tmp_path, monkeypatch):
    mapping_file = tmp_path / "protein_ID_map.json"
    mapping_file.write_text(
        '{"p1_1": ["P1", "candidate enzyme", "MABCDEFGHIKLMNPQRST"]}'
    )
    packet = ProteinPacket(
        protein_id="P1",
        species="Bacteria",
        description="candidate enzyme",
        protein_length=20,
        selected_tools=["blast"],
        candidate_calls=["1.1.1.1", "not_an_enzyme"],
        tool_predictions={
            "blast": [
                {
                    "tool": "blast",
                    "uniprot_acc": "Q00001",
                    "EC_ID": "1.1.1.1",
                    "pident": 90,
                    "qcovs": 100,
                    "bitscore": 300,
                }
            ]
        },
        tool_summaries=[
            {
                "tool": "blast",
                "top_call": "1.1.1.1",
                "top_ec_terms": ["1.1.1.1"],
                "summary_metrics": {"pident": 90, "qcovs": 100, "bitscore": 300},
                "predictions": [
                    {
                        "tool": "blast",
                        "uniprot_acc": "Q00001",
                        "EC_ID": "1.1.1.1",
                        "pident": 90,
                        "qcovs": 100,
                        "bitscore": 300,
                    }
                ],
            }
        ],
    )

    def fake_uniprot_entry(accession):
        assert accession == "Q00001"
        return {
            "entryType": "UniProtKB reviewed (Swiss-Prot)",
            "proteinDescription": {
                "recommendedName": {"fullName": {"value": "known enzyme"}}
            },
            "sequence": {"value": "MABCDEFGHIKLMNPQRST"},
            "features": [
                {
                    "type": "Binding site",
                    "location": {"start": {"value": 4}, "end": {"value": 4}},
                    "ligand": {"name": "substrate"},
                },
                {
                    "type": "Active site",
                    "location": {"start": {"value": 8}, "end": {"value": 8}},
                    "description": "Proton acceptor",
                },
            ],
        }

    monkeypatch.setattr("webapp.active_site._fetch_uniprot_entry", fake_uniprot_entry)

    result = run_active_site_conservation_check(
        packet=packet,
        result_final_call="1.1.1.1",
        mapping_file=mapping_file,
        output_dir=tmp_path / "active_site",
    )

    assert result.action.action_type == "active_site_conservation_check"
    assert result.action.status == "succeeded"
    assert result.action.evidence_added is True
    assert result.evidence
    assert result.predictions
    assert result.predictions[0]["reaction_evidence"]["support_types"] == [
        "active_site_or_motif"
    ]


def test_active_site_conservation_check_records_mismatch_without_support(tmp_path, monkeypatch):
    mapping_file = tmp_path / "protein_ID_map.json"
    mapping_file.write_text(
        '{"p1_1": ["P1", "candidate enzyme", "MABCDEFGHIKLMNPQRST"]}'
    )
    packet = ProteinPacket(
        protein_id="P1",
        species="Bacteria",
        description="candidate enzyme",
        protein_length=20,
        selected_tools=["blast"],
        candidate_calls=["1.1.1.1", "not_an_enzyme"],
        tool_predictions={
            "blast": [
                {
                    "tool": "blast",
                    "uniprot_acc": "Q00002",
                    "EC_ID": "1.1.1.1",
                    "pident": 90,
                    "qcovs": 100,
                    "bitscore": 300,
                    "qstart": 1,
                    "qend": 20,
                    "sstart": 1,
                    "send": 20,
                }
            ]
        },
        tool_summaries=[
            {
                "tool": "blast",
                "top_call": "1.1.1.1",
                "top_ec_terms": ["1.1.1.1"],
                "summary_metrics": {"pident": 90, "qcovs": 100, "bitscore": 300},
                "predictions": [
                    {
                        "tool": "blast",
                        "uniprot_acc": "Q00002",
                        "EC_ID": "1.1.1.1",
                        "pident": 90,
                        "qcovs": 100,
                        "bitscore": 300,
                        "qstart": 1,
                        "qend": 20,
                        "sstart": 1,
                        "send": 20,
                    }
                ],
            }
        ],
    )

    def fake_uniprot_entry(accession):
        assert accession == "Q00002"
        return {
            "entryType": "UniProtKB reviewed (Swiss-Prot)",
            "proteinDescription": {
                "recommendedName": {"fullName": {"value": "known enzyme"}}
            },
            "sequence": {"value": "MABXEFGHIKLMNPQRST"},
            "features": [
                {
                    "type": "Active site",
                    "location": {"start": {"value": 4}, "end": {"value": 4}},
                    "description": "Catalytic residue",
                },
            ],
        }

    monkeypatch.setattr("webapp.active_site._fetch_uniprot_entry", fake_uniprot_entry)

    result = run_active_site_conservation_check(
        packet=packet,
        result_final_call="1.1.1.1",
        mapping_file=mapping_file,
        output_dir=tmp_path / "active_site_mismatch",
    )

    assert result.action.status == "skipped"
    assert result.action.evidence_added is False
    assert result.evidence
    assert result.evidence[0].evidence_added is False
    assert result.evidence[0].metrics["mismatches"] == 1
    assert result.predictions
    assert result.predictions[0]["EC_ID"] == ""
    assert result.predictions[0]["reaction_evidence"]["support_types"] == ["context_only"]
    assert result.predictions[0]["domain_evidence"]["supports_final_call"] == "no"


def test_followup_runs_but_keeps_model_only_candidate_review(example_paths):
    packet = _example_packets(example_paths)["GAM14417.1"]
    initial = HeuristicVerifier().verify(packet)
    result = LocalFollowUpRunner({"input_mode": "example", "ref_dir": str(config.REFERENCE_DIR)}).run(
        packet=packet,
        initial_result=initial,
        verifier=SafeVerifier(mode="mock"),
        literature_bundle=LiteratureBundle(),
        document_evidence=[],
    )
    assert result.followup_triggered is True
    assert result.curation_decision == "REVIEW"
    assert result.biological_call_status == "candidate_proposed"
    assert result.reaction_check_status == "supported"
    assert result.reaction_evidence
    assert result.reaction_evidence[0].reaction_equations
    assert result.reaction_evidence[0].support_types
    assert result.initial_curation_decision == "REVIEW"
    assert any(action.action_type == "reaction_rhea_check" for action in result.followup_actions)
    assert result.followup_evidence


def test_followup_does_not_upgrade_broad_spc06240_to_full_ec(example_paths):
    packet = _example_packets(example_paths)["SPC06240.1"]
    initial = HeuristicVerifier().verify(packet)
    result = LocalFollowUpRunner({"input_mode": "example", "ref_dir": str(config.REFERENCE_DIR)}).run(
        packet=packet,
        initial_result=initial,
        verifier=SafeVerifier(mode="mock"),
        literature_bundle=LiteratureBundle(),
        document_evidence=[],
    )
    assert result.followup_triggered is True
    assert result.curation_decision == "REVIEW"
    assert result.final_call in {"3.-.-.-", "enzyme_unspecified"}
    assert result.followup_decision_change in {"no_new_evidence", "no_change"}


def test_synthetic_strong_unfiltered_hits_can_move_review_to_seal(tmp_path):
    mapping_file = tmp_path / "protein_ID_map.json"
    mapping_file.write_text('{"p1_1": ["P1", "hypothetical nuclease", "MAAAAA"]}')
    blast_filtered = tmp_path / "blast_hits_filtered.tsv"
    foldseek_filtered = tmp_path / "foldseek_hits_filtered.tsv"
    blast_unfiltered = tmp_path / "blast_hits_unfiltered.tsv"
    foldseek_unfiltered = tmp_path / "foldseek_hits_unfiltered.tsv"
    blast_unfiltered.write_text(
        "qseqid\tuniprot_acc\tpident\tqcovs\tevalue\tbitscore\tGO_terms\tEC_numbers\tRhea_IDs\n"
        "p1_1\tQ00001\t75\t100\t1e-80\t350\tGO:0008821\t3.1.21.10\t\n"
    )
    foldseek_unfiltered.write_text(
        "query\ttarget\tfident\talnlen\tmismatch\tgapopen\tqstart\tqend\ttstart\t"
        "tend\tevalue\tbits\trmsd\tprob\tqtmscore\tttmscore\tqcov\ttcov\tqlen\t"
        "tlen\ttheader\ttaxname\tuniprot_acc\tGO_terms\tEC_numbers\tRhea_IDs\n"
        "p1_1\tAF-Q00001-F1-model_v6\t0.6\t100\t0\t0\t1\t100\t1\t100\t1e-40\t500\t"
        "1.0\t0.99\t0.91\t0.90\t1\t1\t100\t100\tknown nuclease\tBacteria\tQ00001\t"
        "GO:0008821\t3.1.21.10\t\n"
    )
    packet = ProteinPacket(
        protein_id="P1",
        species="Bacteria",
        description="hypothetical nuclease",
        protein_length=6,
        selected_tools=["blast", "foldseek"],
        candidate_calls=["enzyme_unspecified", "not_an_enzyme"],
        tool_predictions={},
        tool_summaries=[],
    )
    initial = VerificationResult(
        protein_id="P1",
        final_call="enzyme_unspecified",
        final_call_type="enzyme_unspecified",
        status="uncertain",
        confidence="low",
        overall_rationale="Needs review.",
        literature_summary="No literature.",
        final_decision_summary="Final decision: enzyme unspecified.",
        final_decision_reason="Needs review.",
        confidence_reason="Sparse evidence.",
        literature_reason="No literature.",
        curation_decision="REVIEW",
        candidate_calls=["enzyme_unspecified", "not_an_enzyme"],
    )
    runner = LocalFollowUpRunner(
        {
            "input_mode": "raw",
            "ref_dir": str(config.REFERENCE_DIR),
            "mapping_file": str(mapping_file),
            "tool_files": {
                "blast": str(blast_filtered),
                "foldseek": str(foldseek_filtered),
            },
        }
    )
    result = runner.run(
        packet=packet,
        initial_result=initial,
        verifier=SafeVerifier(mode="mock"),
        literature_bundle=LiteratureBundle(),
        document_evidence=[],
    )
    assert result.followup_triggered is True
    assert result.final_call == "3.1.21.10"
    assert result.curation_decision == "SEAL"
    assert result.followup_decision_change.startswith("REVIEW/enzyme_unspecified")
    assert any(action.status == "succeeded" for action in result.followup_actions)


def test_followup_can_run_three_bounded_rounds(tmp_path):
    mapping_file = tmp_path / "protein_ID_map.json"
    mapping_file.write_text('{"p1_1": ["P1", "hypothetical nuclease", "MAAAAA"]}')
    foldseek_filtered = tmp_path / "foldseek_hits_filtered.tsv"
    foldseek_unfiltered = tmp_path / "foldseek_hits_unfiltered.tsv"
    foldseek_unfiltered.write_text(
        "query\ttarget\tfident\talnlen\tmismatch\tgapopen\tqstart\tqend\ttstart\t"
        "tend\tevalue\tbits\trmsd\tprob\tqtmscore\tttmscore\tqcov\ttcov\tqlen\t"
        "tlen\ttheader\ttaxname\tuniprot_acc\tGO_terms\tEC_numbers\tRhea_IDs\n"
        "p1_1\tAF-Q00001-F1-model_v6\t0.6\t100\t0\t0\t1\t100\t1\t100\t1e-40\t500\t"
        "1.0\t0.99\t0.91\t0.90\t1\t1\t100\t100\tknown nuclease\tBacteria\tQ00001\t"
        "GO:0008821\t3.1.21.10\t\n"
    )
    packet = ProteinPacket(
        protein_id="P1",
        species="Bacteria",
        description="hypothetical nuclease",
        protein_length=6,
        selected_tools=["foldseek"],
        candidate_calls=["3.1.21.10", "not_an_enzyme"],
        tool_predictions={},
        tool_summaries=[],
    )
    initial = VerificationResult(
        protein_id="P1",
        final_call="3.1.21.10",
        final_call_type="full_ec",
        status="uncertain",
        confidence="low",
        overall_rationale="Needs reaction support.",
        literature_summary="No literature.",
        final_decision_summary="Candidate nuclease.",
        final_decision_reason="Missing reaction support.",
        confidence_reason="Sparse evidence.",
        literature_reason="No literature.",
        curation_decision="REVIEW",
        evidence_tier="curated_homology",
        evidence_gaps=["Missing reaction-level support."],
        candidate_calls=["3.1.21.10", "not_an_enzyme"],
    )

    class ThreeRoundVerifier:
        def __init__(self) -> None:
            self.calls = 0

        def verify(self, packet, literature_bundle=None, document_evidence=None):  # noqa: ANN001
            self.calls += 1
            if self.calls == 1:
                return VerificationResult(
                    protein_id="P1",
                    final_call="3.1.21.10",
                    final_call_type="full_ec",
                    status="uncertain",
                    confidence="medium",
                    overall_rationale="Reaction support found, structure still missing.",
                    literature_summary="No literature.",
                    final_decision_summary="Candidate nuclease.",
                    final_decision_reason="Missing Foldseek structural support.",
                    confidence_reason="Reaction support only.",
                    literature_reason="No literature.",
                    curation_decision="REVIEW",
                    evidence_tier="curated_homology",
                    reaction_check_status="supported",
                    evidence_gaps=["Missing Foldseek structural support."],
                    candidate_calls=["3.1.21.10", "not_an_enzyme"],
                )
            return VerificationResult(
                protein_id="P1",
                final_call="3.1.21.10",
                final_call_type="full_ec",
                status="accepted",
                confidence="high",
                overall_rationale="Reaction and structure support agree.",
                literature_summary="No literature.",
                final_decision_summary="Sealed nuclease.",
                final_decision_reason="Reaction and Foldseek support agree.",
                confidence_reason="Multiple evidence types.",
                literature_reason="No literature.",
                curation_decision="SEAL",
                evidence_tier="homology_structure",
                candidate_calls=["3.1.21.10", "not_an_enzyme"],
            )

    verifier = ThreeRoundVerifier()
    result = LocalFollowUpRunner(
        {
            "input_mode": "raw",
            "job_dir": str(tmp_path / "job"),
            "ref_dir": str(config.REFERENCE_DIR),
            "mapping_file": str(mapping_file),
            "tool_files": {"foldseek": str(foldseek_filtered)},
            "max_followup_rounds": 3,
        }
    ).run(
        packet=packet,
        initial_result=initial,
        verifier=verifier,
        literature_bundle=LiteratureBundle(),
        document_evidence=[],
    )
    assert verifier.calls == 2
    assert result.curation_decision == "SEAL"
    assert result.followup_completed_rounds == 3
    assert len(result.followup_round_summaries) == 3
    assert {action.round_number for action in result.followup_actions} == {2, 3}
    assert any(action.action_type == "reaction_rhea_check" for action in result.followup_actions)
    assert any(action.action_type == "unfiltered_foldseek_check" for action in result.followup_actions)


def test_missing_unfiltered_files_are_unavailable(tmp_path):
    mapping_file = tmp_path / "protein_ID_map.json"
    mapping_file.write_text('{"p1_1": ["P1", "hypothetical protein", "MAAAAA"]}')
    packet = ProteinPacket(
        protein_id="P1",
        description="hypothetical protein",
        protein_length=6,
        selected_tools=["blast"],
        candidate_calls=["enzyme_unspecified", "not_an_enzyme"],
        tool_predictions={},
        tool_summaries=[],
    )
    initial = VerificationResult(
        protein_id="P1",
        final_call="enzyme_unspecified",
        final_call_type="enzyme_unspecified",
        status="uncertain",
        confidence="low",
        overall_rationale="Needs review.",
        literature_summary="No literature.",
        curation_decision="REVIEW",
    )
    result = LocalFollowUpRunner(
        {
            "input_mode": "raw",
            "ref_dir": str(config.REFERENCE_DIR),
            "mapping_file": str(mapping_file),
            "tool_files": {"blast": str(tmp_path / "blast_hits_filtered.tsv")},
        }
    ).run(
        packet=packet,
        initial_result=initial,
        verifier=SafeVerifier(mode="mock"),
        literature_bundle=LiteratureBundle(),
        document_evidence=[],
    )
    assert result.followup_triggered is True
    assert any(action.status == "unavailable" for action in result.followup_actions)


def test_enabled_rerun_records_unavailable_when_blast_missing(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "BLASTP_BIN", "definitely_missing_blastp_for_synaps_test")
    monkeypatch.setattr(config, "BLAST_DB_PATH", tmp_path / "missing_blast_db")
    ok, message = check_blast_capability()
    assert ok is False
    assert "not found" in message

    mapping_file = tmp_path / "protein_ID_map.json"
    mapping_file.write_text('{"p1_1": ["P1", "hypothetical protein", "MAAAAA"]}')
    packet = ProteinPacket(
        protein_id="P1",
        description="hypothetical protein",
        protein_length=6,
        selected_tools=["blast"],
        candidate_calls=["enzyme_unspecified", "not_an_enzyme"],
        tool_predictions={},
        tool_summaries=[],
    )
    initial = VerificationResult(
        protein_id="P1",
        final_call="enzyme_unspecified",
        final_call_type="enzyme_unspecified",
        status="uncertain",
        confidence="low",
        overall_rationale="Needs review.",
        literature_summary="No literature.",
        curation_decision="REVIEW",
    )
    result = LocalFollowUpRunner(
        {
            "input_mode": "raw",
            "job_dir": str(tmp_path / "job"),
            "ref_dir": str(config.REFERENCE_DIR),
            "mapping_file": str(mapping_file),
            "tool_files": {"blast": str(tmp_path / "blast_hits_filtered.tsv")},
            "enable_local_reruns": True,
            "rerun_tools": ["blast"],
        }
    ).run(
        packet=packet,
        initial_result=initial,
        verifier=SafeVerifier(mode="mock"),
        literature_bundle=LiteratureBundle(),
        document_evidence=[],
    )
    blast_actions = [action for action in result.followup_actions if action.action_type == "blast_rerun"]
    assert blast_actions
    assert blast_actions[0].status == "unavailable"


def test_synthetic_strong_local_reruns_can_move_review_to_seal(tmp_path, monkeypatch):
    blast_bin = _fake_blastp(tmp_path)
    foldseek_bin = _fake_foldseek(tmp_path)
    blast_db_prefix = tmp_path / "blast_db" / "uniprot_sprot"
    blast_db_prefix.parent.mkdir()
    (tmp_path / "blast_db" / "uniprot_sprot.pin").write_text("mock")
    foldseek_db = tmp_path / "foldseek_db"
    foldseek_db.mkdir()
    pdb_dir = tmp_path / "pdbs"
    pdb_dir.mkdir()
    (pdb_dir / "p1_1.pdb").write_text("HEADER    MOCK\n")

    monkeypatch.setattr(config, "BLASTP_BIN", str(blast_bin))
    monkeypatch.setattr(config, "BLAST_DB_PATH", blast_db_prefix)
    monkeypatch.setattr(config, "FOLDSEEK_BIN", str(foldseek_bin))
    monkeypatch.setattr(config, "FOLDSEEK_DB_PATH", foldseek_db)
    monkeypatch.setattr(config, "BLAST_RERUN_TIMEOUT_SECONDS", 20)
    monkeypatch.setattr(config, "FOLDSEEK_RERUN_TIMEOUT_SECONDS", 20)

    assert check_blast_capability()[0] is True
    assert check_foldseek_capability()[0] is True

    mapping_file = tmp_path / "protein_ID_map.json"
    mapping_file.write_text('{"p1_1": ["P1", "hypothetical nuclease", "MAAAAA"]}')
    packet = ProteinPacket(
        protein_id="P1",
        species="Bacteria",
        description="hypothetical nuclease",
        protein_length=6,
        selected_tools=["blast", "foldseek"],
        candidate_calls=["enzyme_unspecified", "not_an_enzyme"],
        tool_predictions={},
        tool_summaries=[],
    )
    initial = VerificationResult(
        protein_id="P1",
        final_call="enzyme_unspecified",
        final_call_type="enzyme_unspecified",
        status="uncertain",
        confidence="low",
        overall_rationale="Needs review.",
        literature_summary="No literature.",
        final_decision_summary="Final decision: enzyme unspecified.",
        final_decision_reason="Needs review.",
        confidence_reason="Sparse evidence.",
        literature_reason="No literature.",
        curation_decision="REVIEW",
        candidate_calls=["enzyme_unspecified", "not_an_enzyme"],
    )
    result = LocalFollowUpRunner(
        {
            "input_mode": "raw",
            "job_dir": str(tmp_path / "job"),
            "ref_dir": str(config.REFERENCE_DIR),
            "mapping_file": str(mapping_file),
            "tool_files": {
                "blast": str(tmp_path / "blast_hits_filtered.tsv"),
                "foldseek": str(tmp_path / "foldseek_hits_filtered.tsv"),
            },
            "pdb_dir": str(pdb_dir),
            "enable_local_reruns": True,
            "rerun_tools": ["blast", "foldseek"],
        }
    ).run(
        packet=packet,
        initial_result=initial,
        verifier=SafeVerifier(mode="mock"),
        literature_bundle=LiteratureBundle(),
        document_evidence=[],
    )

    assert result.followup_triggered is True
    assert result.final_call == "3.1.21.10"
    assert result.curation_decision == "SEAL"
    rerun_actions = [
        action for action in result.followup_actions if action.action_type in {"blast_rerun", "foldseek_rerun"}
    ]
    assert {action.action_type for action in rerun_actions} == {"blast_rerun", "foldseek_rerun"}
    assert all(action.status == "succeeded" for action in rerun_actions)
    assert all(action.command_summary for action in rerun_actions)
    assert all(action.output_files for action in rerun_actions)


def test_llm_feedback_selects_relaxed_rerun_profiles(tmp_path, monkeypatch):
    blast_bin = _fake_blastp(tmp_path)
    foldseek_bin = _fake_foldseek(tmp_path)
    blast_db_prefix = tmp_path / "blast_db" / "uniprot_sprot"
    blast_db_prefix.parent.mkdir()
    (tmp_path / "blast_db" / "uniprot_sprot.pin").write_text("mock")
    foldseek_db = tmp_path / "foldseek_db"
    foldseek_db.mkdir()
    pdb_dir = tmp_path / "pdbs"
    pdb_dir.mkdir()
    (pdb_dir / "p1_1.pdb").write_text("HEADER    MOCK\n")

    monkeypatch.setattr(config, "BLASTP_BIN", str(blast_bin))
    monkeypatch.setattr(config, "BLAST_DB_PATH", blast_db_prefix)
    monkeypatch.setattr(config, "FOLDSEEK_BIN", str(foldseek_bin))
    monkeypatch.setattr(config, "FOLDSEEK_DB_PATH", foldseek_db)
    monkeypatch.setattr(config, "BLAST_RERUN_TIMEOUT_SECONDS", 20)
    monkeypatch.setattr(config, "FOLDSEEK_RERUN_TIMEOUT_SECONDS", 20)

    mapping_file = tmp_path / "protein_ID_map.json"
    mapping_file.write_text('{"p1_1": ["P1", "hypothetical nuclease", "MAAAAA"]}')
    packet = ProteinPacket(
        protein_id="P1",
        species="Bacteria",
        description="hypothetical nuclease",
        protein_length=6,
        selected_tools=["blast", "foldseek"],
        candidate_calls=["enzyme_unspecified", "not_an_enzyme"],
        tool_predictions={},
        tool_summaries=[],
    )
    initial = VerificationResult(
        protein_id="P1",
        final_call="enzyme_unspecified",
        final_call_type="enzyme_unspecified",
        status="uncertain",
        confidence="low",
        overall_rationale="Needs review.",
        literature_summary="No literature.",
        final_decision_summary="Final decision: enzyme unspecified.",
        final_decision_reason="Needs review.",
        confidence_reason="Sparse evidence.",
        literature_reason="No literature.",
        curation_decision="REVIEW",
        evidence_gaps=[
            "Missing BLAST support from a curated homology hit.",
            "Missing Foldseek structural support.",
        ],
        recommended_next_actions=[
            "Run relaxed BLAST against Swiss-Prot.",
            "Run Foldseek with higher recall to recover structural homologs.",
        ],
        candidate_calls=["enzyme_unspecified", "not_an_enzyme"],
    )
    result = LocalFollowUpRunner(
        {
            "input_mode": "raw",
            "job_dir": str(tmp_path / "job"),
            "ref_dir": str(config.REFERENCE_DIR),
            "mapping_file": str(mapping_file),
            "tool_files": {
                "blast": str(tmp_path / "blast_hits_filtered.tsv"),
                "foldseek": str(tmp_path / "foldseek_hits_filtered.tsv"),
            },
            "pdb_dir": str(pdb_dir),
            "enable_local_reruns": True,
            "rerun_tools": ["blast", "foldseek"],
        }
    ).run(
        packet=packet,
        initial_result=initial,
        verifier=SafeVerifier(mode="mock"),
        literature_bundle=LiteratureBundle(),
        document_evidence=[],
    )

    actions = {action.action_type: action for action in result.followup_actions}
    assert actions["blast_rerun"].rerun_profile == "relaxed_homology"
    assert actions["blast_rerun"].rerun_parameters["evalue"] == "1e-2"
    assert actions["blast_rerun"].rerun_parameters["min_qcov"] == 30.0
    assert actions["foldseek_rerun"].rerun_profile == "relaxed_structure"
    assert actions["foldseek_rerun"].rerun_parameters["min_qtmscore"] == 0.35
    assert actions["foldseek_rerun"].rerun_parameters["max_targets"] == 100
    assert actions["blast_rerun"].llm_feedback_used
    assert actions["foldseek_rerun"].llm_feedback_used


def test_trembl_blast_rerun_uses_accession_maps_as_evidence(tmp_path, monkeypatch):
    blast_bin = tmp_path / "blastp"
    blast_bin.write_text(
        """#!/usr/bin/env python3
import sys
out = sys.argv[sys.argv.index("-out") + 1]
with open(out, "w") as handle:
    handle.write("p1_1\\ttr|A0A000001|TREMBL_PROTEIN\\t55\\t220\\t1\\t220\\t1\\t220\\t90\\t90\\t1e-30\\t180\\n")
"""
    )
    blast_bin.chmod(0o755)
    trembl_db = tmp_path / "trembl_db" / "uniprot_trembl"
    trembl_db.parent.mkdir()
    (tmp_path / "trembl_db" / "uniprot_trembl.pin").write_text("mock")
    trembl_ref = tmp_path / "trembl_ref"
    trembl_ref.mkdir()
    (trembl_ref / "trembl_go_dict.json").write_text('{"A0A000001": ["GO:0008821"]}')
    (trembl_ref / "trembl_ec_dict.json").write_text('{"A0A000001": ["3.1.21.10"]}')
    (trembl_ref / "trembl_rhea_dict.json").write_text('{"A0A000001": ["12345"]}')

    monkeypatch.setattr(config, "BLASTP_BIN", str(blast_bin))
    monkeypatch.setattr(config, "TREMBL_BLAST_DB_PATH", trembl_db)
    monkeypatch.setattr(config, "TREMBL_REF_DIR", trembl_ref)
    monkeypatch.setattr(config, "BLAST_RERUN_TIMEOUT_SECONDS", 20)

    mapping_file = tmp_path / "protein_ID_map.json"
    mapping_file.write_text('{"p1_1": ["P1", "hypothetical nuclease", "MAAAAA"]}')
    packet = ProteinPacket(
        protein_id="P1",
        species="Bacteria",
        description="hypothetical nuclease",
        protein_length=6,
        selected_tools=["blast"],
        candidate_calls=["enzyme_unspecified", "not_an_enzyme"],
        tool_predictions={},
        tool_summaries=[],
    )
    initial = VerificationResult(
        protein_id="P1",
        final_call="enzyme_unspecified",
        final_call_type="enzyme_unspecified",
        status="uncertain",
        confidence="low",
        overall_rationale="Needs review.",
        literature_summary="No literature.",
        final_decision_summary="Final decision: enzyme unspecified.",
        final_decision_reason="Needs review.",
        confidence_reason="Sparse evidence.",
        literature_reason="No literature.",
        curation_decision="REVIEW",
        candidate_calls=["enzyme_unspecified", "not_an_enzyme"],
    )
    result = LocalFollowUpRunner(
        {
            "input_mode": "raw",
            "job_dir": str(tmp_path / "job"),
            "ref_dir": str(config.REFERENCE_DIR),
            "mapping_file": str(mapping_file),
            "tool_files": {"blast": str(tmp_path / "blast_hits_filtered.tsv")},
            "enable_local_reruns": True,
            "rerun_tools": ["trembl"],
        }
    ).run(
        packet=packet,
        initial_result=initial,
        verifier=SafeVerifier(mode="mock"),
        literature_bundle=LiteratureBundle(),
        document_evidence=[],
    )

    trembl_actions = [
        action for action in result.followup_actions if action.action_type == "trembl_blast_rerun"
    ]
    assert trembl_actions
    assert trembl_actions[0].status == "succeeded"
    assert any(item.source == "TrEMBL BLAST rerun" for item in result.followup_evidence)
    assert "3.1.21.10" in result.candidate_calls
    by_tool = {item.tool: item for item in result.tool_verdicts}
    assert by_tool["trembl_blast"].tool_verdict == "supportive"


def test_trembl_blast_rerun_can_fill_missing_maps_from_uniprot_api(tmp_path, monkeypatch):
    blast_bin = tmp_path / "blastp"
    blast_bin.write_text(
        """#!/usr/bin/env python3
import sys
out = sys.argv[sys.argv.index("-out") + 1]
with open(out, "w") as handle:
    handle.write("p1_1\\ttr|A0A000002|TREMBL_PROTEIN\\t62\\t220\\t1\\t220\\t1\\t220\\t95\\t95\\t1e-35\\t210\\n")
"""
    )
    blast_bin.chmod(0o755)
    trembl_db = tmp_path / "trembl_db" / "uniprot_trembl"
    trembl_db.parent.mkdir()
    (tmp_path / "trembl_db" / "uniprot_trembl.pin").write_text("mock")
    trembl_ref = tmp_path / "trembl_ref"
    trembl_ref.mkdir()

    monkeypatch.setattr(config, "BLASTP_BIN", str(blast_bin))
    monkeypatch.setattr(config, "TREMBL_BLAST_DB_PATH", trembl_db)
    monkeypatch.setattr(config, "TREMBL_REF_DIR", trembl_ref)
    monkeypatch.setattr(config, "ENABLE_TREMBL_API_MAPPING", True)
    monkeypatch.setattr(config, "BLAST_RERUN_TIMEOUT_SECONDS", 20)

    from webapp import local_tools

    monkeypatch.setattr(
        local_tools,
        "fetch_tr_embl_annotations",
        lambda accessions: {
            "A0A000002": {
                "go_terms": ["GO:0008821"],
                "ec_terms": ["3.1.21.10"],
                "rhea_ids": ["12345"],
                "protein_name": "crossover junction endonuclease",
            }
        },
    )

    assert check_trembl_capability()[0] is True

    mapping_file = tmp_path / "protein_ID_map.json"
    mapping_file.write_text('{"p1_1": ["P1", "hypothetical nuclease", "MAAAAA"]}')
    packet = ProteinPacket(
        protein_id="P1",
        species="Bacteria",
        description="hypothetical nuclease",
        protein_length=6,
        selected_tools=["blast"],
        candidate_calls=["enzyme_unspecified", "not_an_enzyme"],
        tool_predictions={},
        tool_summaries=[],
    )
    initial = VerificationResult(
        protein_id="P1",
        final_call="enzyme_unspecified",
        final_call_type="enzyme_unspecified",
        status="uncertain",
        confidence="low",
        overall_rationale="Needs review.",
        literature_summary="No literature.",
        final_decision_summary="Final decision: enzyme unspecified.",
        final_decision_reason="Needs review.",
        confidence_reason="Sparse evidence.",
        literature_reason="No literature.",
        curation_decision="REVIEW",
        candidate_calls=["enzyme_unspecified", "not_an_enzyme"],
    )
    result = LocalFollowUpRunner(
        {
            "input_mode": "raw",
            "job_dir": str(tmp_path / "job"),
            "ref_dir": str(config.REFERENCE_DIR),
            "mapping_file": str(mapping_file),
            "tool_files": {"blast": str(tmp_path / "blast_hits_filtered.tsv")},
            "enable_local_reruns": True,
            "rerun_tools": ["trembl"],
        }
    ).run(
        packet=packet,
        initial_result=initial,
        verifier=SafeVerifier(mode="mock"),
        literature_bundle=LiteratureBundle(),
        document_evidence=[],
    )

    trembl_actions = [
        action for action in result.followup_actions if action.action_type == "trembl_blast_rerun"
    ]
    assert trembl_actions[0].status == "succeeded"
    assert "3.1.21.10" in result.candidate_calls
    assert any(item.hit_id == "A0A000002" for item in result.followup_evidence)


def test_interproscan_domain_scan_adds_tool_backed_domain_evidence(tmp_path, monkeypatch):
    interproscan = tmp_path / "interproscan.sh"
    interproscan.write_text(
        """#!/usr/bin/env python3
import sys
out = sys.argv[sys.argv.index("-o") + 1]
with open(out, "w") as handle:
    handle.write("p1_1\\tmd5\\t6\\tPfam\\tPF00001\\tNuclease family\\t1\\t6\\t42.0\\tT\\t01-01-2026\\tIPR000001\\tCatalytic nuclease domain\\tGO:0004518\\t-\\n")
"""
    )
    interproscan.chmod(0o755)
    monkeypatch.setattr(config, "INTERPROSCAN_BIN", str(interproscan))
    monkeypatch.setattr(config, "INTERPROSCAN_TIMEOUT_SECONDS", 20)

    mapping_file = tmp_path / "protein_ID_map.json"
    mapping_file.write_text('{"p1_1": ["P1", "hypothetical nuclease", "MAAAAA"]}')
    packet = ProteinPacket(
        protein_id="P1",
        species="Bacteria",
        description="hypothetical nuclease",
        protein_length=6,
        selected_tools=["clean"],
        candidate_calls=["enzyme_unspecified", "not_an_enzyme"],
        tool_predictions={},
        tool_summaries=[],
    )
    initial = VerificationResult(
        protein_id="P1",
        final_call="enzyme_unspecified",
        final_call_type="enzyme_unspecified",
        status="uncertain",
        confidence="low",
        overall_rationale="Needs review.",
        literature_summary="No literature.",
        final_decision_summary="Final decision: enzyme unspecified.",
        final_decision_reason="Needs domain evidence.",
        confidence_reason="Sparse evidence.",
        literature_reason="No literature.",
        curation_decision="REVIEW",
        evidence_tier="insufficient",
        evidence_gaps=["Domain and active-site evidence is missing."],
        candidate_calls=["enzyme_unspecified", "not_an_enzyme"],
    )
    result = LocalFollowUpRunner(
        {
            "input_mode": "raw",
            "job_dir": str(tmp_path / "job"),
            "ref_dir": str(config.REFERENCE_DIR),
            "mapping_file": str(mapping_file),
            "tool_files": {"clean": str(tmp_path / "clean_predictions.csv")},
            "enable_domain_scans": True,
            "domain_scan_tools": ["interproscan"],
        }
    ).run(
        packet=packet,
        initial_result=initial,
        verifier=SafeVerifier(mode="mock"),
        literature_bundle=LiteratureBundle(),
        document_evidence=[],
    )

    scan_actions = [
        action for action in result.followup_actions if action.action_type == "interproscan_scan"
    ]
    assert scan_actions
    assert scan_actions[0].status == "succeeded"
    assert result.domain_evidence
    assert any(item.domain_id == "IPR000001" for item in result.domain_evidence)


def _fake_blastp(tmp_path: Path) -> Path:
    script = tmp_path / "blastp"
    script.write_text(
        """#!/usr/bin/env python3
import sys
out = sys.argv[sys.argv.index("-out") + 1]
with open(out, "w") as handle:
    handle.write("p1_1\\tsp|Q46896|YGBT_ECOLI\\t75\\t290\\t1\\t290\\t1\\t290\\t100\\t100\\t1e-80\\t350\\n")
"""
    )
    script.chmod(0o755)
    return script


def _fake_foldseek(tmp_path: Path) -> Path:
    script = tmp_path / "foldseek"
    script.write_text(
        """#!/usr/bin/env python3
import sys
out = sys.argv[4]
with open(out, "w") as handle:
    handle.write("query\\ttarget\\tfident\\talnlen\\tmismatch\\tgapopen\\tqstart\\tqend\\ttstart\\ttend\\tevalue\\tbits\\trmsd\\tprob\\tqtmscore\\tttmscore\\tqcov\\ttcov\\tqlen\\ttlen\\ttheader\\ttaxname\\n")
    handle.write("p1_1\\tAF-Q46896-F1-model_v6\\t0.6\\t100\\t0\\t0\\t1\\t100\\t1\\t100\\t1e-40\\t500\\t1.0\\t0.99\\t0.91\\t0.90\\t1\\t1\\t100\\t100\\tknown nuclease\\tBacteria\\n")
"""
    )
    script.chmod(0o755)
    return script
