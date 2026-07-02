from __future__ import annotations

import io
import json
import importlib

from fastapi.testclient import TestClient

from webapp import config
from webapp.app import app
from webapp.db import create_job
from webapp.job_runner import run_job


def test_example_job_completes_and_exports(example_paths, monkeypatch):
    monkeypatch.setattr(config, "SYNC_JOB_PROCESSING", True)
    client = TestClient(app)
    response = client.post(
        "/jobs",
        data={
            "job_name": "example-job",
            "species": "multispecies",
            "verifier_mode": "mock",
            "use_example": "1",
            "use_blast": "1",
            "use_foldseek": "1",
            "use_deepgose": "1",
            "use_proteinfer": "1",
            "use_protrek": "1",
            "use_clean": "1",
        },
        follow_redirects=True,
    )
    assert response.status_code == 200
    assert "example-job" in response.text
    assert "NP_215039.1_532" in response.text
    assert "Decision summary" in response.text
    assert "Curation" in response.text
    assert "Needs review" in response.text
    assert "Download Static HTML" in response.text

    job_url = str(response.request.url)
    export_json = client.get(f"{job_url}/export.json")
    assert export_json.status_code == 200
    payload = export_json.json()
    assert isinstance(payload, list)
    assert len(payload) == 10
    assert payload[0]["tool_verdicts"] is not None
    assert "citations" in payload[0]
    assert "final_decision_summary" in payload[0]
    assert "decisive_evidence" in payload[0]
    assert "literature_evidence" in payload[0]
    assert "literature_support_level" in payload[0]
    assert "document_evidence" in payload[0]
    assert "document_support_summary" in payload[0]
    assert "curation_decision" in payload[0]
    assert "curation_route" in payload[0]
    assert "decision_path" in payload[0]
    assert "recommended_next_actions" in payload[0]
    assert "biological_call_status" in payload[0]
    assert "evidence_tier" in payload[0]
    assert "reaction_check_status" in payload[0]
    assert "reaction_check_reason" in payload[0]
    assert "specific_ec_candidates" in payload[0]
    assert "domain_evidence" in payload[0]
    assert "evidence_provenance" in payload[0]
    assert "seal_reason_summary" in payload[0]
    assert "followup_triggered" in payload[0]
    assert "followup_actions" in payload[0]
    assert "followup_summary" in payload[0]
    assert "review_reason_categories" in payload[0]

    export_overview_tsv = client.get(f"{job_url}/export.tsv")
    assert export_overview_tsv.status_code == 200
    assert "curation_decision" in export_overview_tsv.text
    assert "curation_route" in export_overview_tsv.text
    assert "biological_call_status" in export_overview_tsv.text
    assert "evidence_tier" in export_overview_tsv.text
    assert "reaction_check_status" in export_overview_tsv.text
    assert "specific_ec_candidates" in export_overview_tsv.text
    assert "domain_evidence_summary" in export_overview_tsv.text
    assert "evidence_provenance" in export_overview_tsv.text
    assert "seal_reason_summary" in export_overview_tsv.text
    assert "decision_path" in export_overview_tsv.text
    assert "final_decision_reason" in export_overview_tsv.text
    assert "confidence_reason" in export_overview_tsv.text
    assert "literature_support_level" in export_overview_tsv.text
    assert "document_support_summary" in export_overview_tsv.text
    assert "verification_warning" in export_overview_tsv.text
    assert "followup_triggered" in export_overview_tsv.text
    assert "followup_decision_change" in export_overview_tsv.text
    assert "review_reason_categories" in export_overview_tsv.text

    export_tool_tsv = client.get(f"{job_url}/export.tsv?kind=tool")
    assert export_tool_tsv.status_code == 200
    assert "tool_supports_final_call" in export_tool_tsv.text

    export_literature_tsv = client.get(f"{job_url}/export.tsv?kind=literature")
    assert export_literature_tsv.status_code == 200
    assert "abstract_excerpt" in export_literature_tsv.text

    export_documents_tsv = client.get(f"{job_url}/export.tsv?kind=documents")
    assert export_documents_tsv.status_code == 200
    assert "conclusion_excerpt" in export_documents_tsv.text

    export_followup_tsv = client.get(f"{job_url}/export.tsv?kind=followup")
    assert export_followup_tsv.status_code == 200
    assert "action_type" in export_followup_tsv.text

    export_reaction_tsv = client.get(f"{job_url}/export.tsv?kind=reaction")
    assert export_reaction_tsv.status_code == 200
    assert "reaction_equations" in export_reaction_tsv.text

    export_domain_tsv = client.get(f"{job_url}/export.tsv?kind=domain")
    assert export_domain_tsv.status_code == 200
    assert "domain_id" in export_domain_tsv.text

    export_benchmark_tsv = client.get(f"{job_url}/export.tsv?kind=benchmark")
    assert export_benchmark_tsv.status_code == 200
    assert "raw_synaps_full_ec_candidates" in export_benchmark_tsv.text
    assert "expert_reference_provided" in export_benchmark_tsv.text
    assert "review_reason_" in export_benchmark_tsv.text

    export_expert_tsv = client.get(f"{job_url}/export.tsv?kind=expert")
    assert export_expert_tsv.status_code == 200
    assert "expert_match_status" in export_expert_tsv.text

    export_gem_tsv = client.get(f"{job_url}/export.tsv?kind=gem")
    assert export_gem_tsv.status_code == 200
    assert "should_include_in_gem" in export_gem_tsv.text

    export_nextflow_json = client.get(f"{job_url}/export.nextflow.json")
    assert export_nextflow_json.status_code == 200
    assert export_nextflow_json.json()["schema"] == "synaps_verifier_nextflow_manifest_v1"

    benchmark_page = client.get(f"{job_url}/benchmark")
    assert benchmark_page.status_code == 200
    assert "Benchmark Summary" in benchmark_page.text
    assert "REVIEW" in benchmark_page.text
    assert "REVIEW Reason Breakdown" in benchmark_page.text
    assert "Expert Comparison" in benchmark_page.text
    assert "Representative Cases" in benchmark_page.text

    export_static_html = client.get(f"{job_url}/export.html")
    assert export_static_html.status_code == 200
    assert "SYNAPS Verification Report" in export_static_html.text
    assert "Results Overview" in export_static_html.text
    assert "Protein Details" in export_static_html.text
    assert "Decision Diagram" in export_static_html.text
    assert "Measurable Improvement Summary" in export_static_html.text
    assert "REVIEW Reason Breakdown" in export_static_html.text
    assert "Expert Comparison" in export_static_html.text
    assert "Representative Cases" in export_static_html.text
    assert "Seal provenance" in export_static_html.text
    assert "Follow-up Verification Loop" in export_static_html.text
    assert "Per-tool Analysis" in export_static_html.text

    protein_url = f"{job_url}/proteins/NP_217192.1_2666"
    protein_page = client.get(protein_url)
    assert protein_page.status_code == 200
    assert "Final Decision" in protein_page.text
    assert "Sealed annotation" in protein_page.text
    assert "Evidence tier" in protein_page.text
    assert "Reaction check" in protein_page.text
    assert "Seal provenance" in protein_page.text
    assert "Curator Feedback" in protein_page.text
    assert "Decision Path" in protein_page.text
    assert "Step-by-step route" in protein_page.text
    assert "Follow-up Verification Loop" in protein_page.text
    assert "External Knowledge Evidence" in protein_page.text
    assert "Evidence Snapshot" in protein_page.text
    assert "Curation Checks" in protein_page.text
    assert "REVIEW reason categories" in protein_page.text
    assert "Per-tool Analysis" in protein_page.text


def test_expert_reference_template_downloads():
    client = TestClient(app)
    response = client.get("/expert_reference_template.tsv")
    assert response.status_code == 200
    assert "protein_id\texpected_call\texpected_decision\tnotes" in response.text
    assert "CDG20170.1" in response.text


def test_missing_selected_tool_file_returns_error(monkeypatch):
    monkeypatch.setattr(config, "SYNC_JOB_PROCESSING", True)
    client = TestClient(app)
    mapping_payload = io.BytesIO(b'{"X1":["X1","desc","AAAA"]}')
    response = client.post(
        "/jobs",
        data={
            "job_name": "bad-job",
            "species": "multispecies",
            "verifier_mode": "mock",
            "use_blast": "1",
        },
        files={"mapping_file": ("mapping.json", mapping_payload, "application/json")},
    )
    assert response.status_code == 200
    assert "missing its input file" in response.text


def test_openai_mode_requires_key(monkeypatch):
    monkeypatch.setattr(config, "OPENAI_API_KEY", "")
    client = TestClient(app)
    response = client.post(
        "/jobs",
        data={
            "job_name": "openai-job",
            "species": "multispecies",
            "verifier_mode": "openai",
            "use_example": "1",
            "use_blast": "1",
        },
    )
    assert response.status_code == 200
    assert "OPENAI_API_KEY is missing" in response.text


def test_config_loads_openai_key_from_dotenv(tmp_path, monkeypatch):
    env_file = tmp_path / "webapp.env"
    env_file.write_text('OPENAI_API_KEY="sk-test-from-dotenv"\nOPENAI_MODEL=gpt-5\n')
    monkeypatch.delenv("OPENAI_API_KEY", raising=False)
    monkeypatch.delenv("OPENAI_MODEL", raising=False)
    monkeypatch.setenv("SYNAPS_WEBAPP_ENV_FILE", str(env_file))
    reloaded = importlib.reload(config)
    try:
        assert reloaded.OPENAI_API_KEY == "sk-test-from-dotenv"
        assert reloaded.OPENAI_MODEL == "gpt-5"
    finally:
        monkeypatch.delenv("SYNAPS_WEBAPP_ENV_FILE", raising=False)
        monkeypatch.delenv("OPENAI_API_KEY", raising=False)
        monkeypatch.delenv("OPENAI_MODEL", raising=False)
        importlib.reload(config)


def test_job_live_fragment_renders_partial_results(example_paths):
    (config.JOBS_ROOT / "job123").mkdir(parents=True, exist_ok=True)
    create_job(
        job_id="job123",
        name="live-job",
        species="multispecies",
        verifier_mode="mock",
        selected_tools=["blast", "foldseek", "deepgose", "proteinfer", "protrek", "clean"],
        input_manifest={},
    )
    manifest = {
        "job_dir": str(config.JOBS_ROOT / "job123"),
        "species": "multispecies",
        "selected_tools": ["blast", "foldseek", "deepgose", "proteinfer", "protrek", "clean"],
        "ref_dir": str(config.REFERENCE_DIR),
        "input_mode": "compiled",
        "compiled_json": str(example_paths["compiled_json"]),
        "enzyme_ids": str(example_paths["enzyme_ids"]),
        "min_probabilities": {
            "clean": 0.5,
            "deepgose": 0.5,
            "proteinfer": 0.5,
            "protrek": 0.5,
        },
    }
    run_job(job_id="job123", manifest=manifest, verifier_mode="mock")

    client = TestClient(app)
    response = client.get("/jobs/job123/live")
    assert response.status_code == 200
    assert "Current protein" in response.text
    assert "CDG20170.1" in response.text


def test_running_job_allows_partial_detail(monkeypatch):
    create_job(
        job_id="job456",
        name="partial-job",
        species="multispecies",
        verifier_mode="mock",
        selected_tools=["blast"],
        input_manifest={},
    )
    from webapp.schemas import VerificationResult
    from webapp.db import upsert_result, update_job

    result = VerificationResult(
        protein_id="P1",
        final_call="3.1.21.10",
        final_call_type="full_ec",
        status="accepted",
        confidence="high",
        verification_warning="OpenAI verification failed, so this result uses heuristic fallback.",
        overall_rationale="test rationale",
        literature_summary="No abstract-backed evidence was retrieved before adjudication.",
        literature_support_level="none",
        final_decision_summary="Final decision: 3.1.21.10 (accepted, high confidence).",
        final_decision_reason="test rationale",
        decisive_evidence=[],
        conflicting_evidence=[],
        evidence_gaps=[],
        confidence_reason="test confidence",
        literature_reason="test literature",
        abstract_support_summary="No abstract-backed literature evidence was available.",
        abstract_conflicts=[],
        abstract_gaps=[],
        citations=[],
        literature_evidence=[],
        tool_verdicts=[],
        candidate_calls=["3.1.21.10", "not_an_enzyme"],
    )
    upsert_result("job456", result)
    update_job("job456", status="running", current_protein_id="P2", progress_current=1, progress_total=2)

    client = TestClient(app)
    response = client.get("/jobs/job456/proteins/P1")
    assert response.status_code == 200
    assert "Partial result while job is still running" in response.text
    assert "Verifier warning" in response.text
    feedback = client.post(
        "/jobs/job456/proteins/P1/feedback",
        data={
            "reviewer": "Helen",
            "verdict": "needs_tool",
            "requested_tool": "InterProScan",
            "notes": "Need motif confirmation.",
        },
        follow_redirects=True,
    )
    assert feedback.status_code == 200
    assert "Saved feedback" in feedback.text
    assert "InterProScan" in feedback.text


def test_running_job_unknown_protein_returns_not_available(monkeypatch):
    create_job(
        job_id="job789",
        name="partial-job-miss",
        species="multispecies",
        verifier_mode="mock",
        selected_tools=["blast"],
        input_manifest={},
    )
    from webapp.db import update_job

    update_job("job789", status="running", current_protein_id="P2", progress_current=0, progress_total=2)

    client = TestClient(app)
    response = client.get("/jobs/job789/proteins/P2")
    assert response.status_code == 404
    assert response.json()["detail"] == "Protein result not available yet"


def test_live_fragment_shows_partial_results_while_running():
    create_job(
        job_id="job999",
        name="running-job",
        species="multispecies",
        verifier_mode="mock",
        selected_tools=["blast"],
        input_manifest={},
    )
    from webapp.schemas import VerificationResult
    from webapp.db import upsert_result, update_job

    result = VerificationResult(
        protein_id="Pdone",
        final_call="3.1.21.10",
        final_call_type="full_ec",
        status="accepted",
        confidence="high",
        verification_warning="OpenAI verification failed, so this result uses heuristic fallback.",
        overall_rationale="test rationale",
        literature_summary="No abstract-backed evidence was retrieved before adjudication.",
        literature_support_level="none",
        final_decision_summary="Final decision: 3.1.21.10 (accepted, high confidence).",
        final_decision_reason="test rationale",
        decisive_evidence=[],
        conflicting_evidence=[],
        evidence_gaps=[],
        confidence_reason="test confidence",
        literature_reason="test literature",
        abstract_support_summary="No abstract-backed literature evidence was available.",
        abstract_conflicts=[],
        abstract_gaps=[],
        citations=[],
        literature_evidence=[],
        tool_verdicts=[],
        candidate_calls=["3.1.21.10", "not_an_enzyme"],
    )
    upsert_result("job999", result)
    update_job(
        "job999",
        status="running",
        current_protein_id="Pnext",
        progress_current=1,
        progress_total=2,
    )

    client = TestClient(app)
    response = client.get("/jobs/job999/live")
    assert response.status_code == 200
    assert "Current protein" in response.text
    assert "Pnext" in response.text
    assert "Pdone" in response.text
    assert "No protein has finished yet" not in response.text
    assert "Final decision: 3.1.21.10" in response.text


def test_running_job_can_be_cancelled():
    create_job(
        job_id="jobcancel",
        name="cancel-job",
        species="multispecies",
        verifier_mode="mock",
        selected_tools=["blast"],
        input_manifest={},
    )
    from webapp.db import get_job, update_job

    update_job(
        "jobcancel",
        status="running",
        current_protein_id="P1",
        progress_current=0,
        progress_total=2,
    )

    client = TestClient(app)
    response = client.post("/jobs/jobcancel/cancel", follow_redirects=False)
    assert response.status_code == 303
    job = get_job("jobcancel")
    assert job is not None
    assert job["status"] == "cancel_requested"
    assert "Stop requested" in job["error_message"]


def test_static_export_available_for_running_partial_results():
    create_job(
        job_id="jobpartialhtml",
        name="partial-html-job",
        species="multispecies",
        verifier_mode="mock",
        selected_tools=["blast"],
        input_manifest={"job_dir": str(config.JOBS_ROOT / "jobpartialhtml")},
    )
    from webapp.schemas import VerificationResult
    from webapp.db import upsert_result, update_job

    (config.JOBS_ROOT / "jobpartialhtml").mkdir(parents=True, exist_ok=True)
    result = VerificationResult(
        protein_id="Pdone",
        final_call="3.1.21.10",
        final_call_type="full_ec",
        status="accepted",
        confidence="high",
        overall_rationale="test rationale",
        literature_summary="No abstract-backed evidence was retrieved before adjudication.",
        final_decision_summary="Final decision: 3.1.21.10 (accepted, high confidence).",
        final_decision_reason="test rationale",
        confidence_reason="test confidence",
        literature_reason="test literature",
        abstract_support_summary="No abstract-backed literature evidence was available.",
        candidate_calls=["3.1.21.10", "not_an_enzyme"],
    )
    upsert_result("jobpartialhtml", result)
    update_job(
        "jobpartialhtml",
        status="running",
        current_protein_id="Pnext",
        progress_current=1,
        progress_total=2,
    )

    client = TestClient(app)
    response = client.get("/jobs/jobpartialhtml/export.html")
    assert response.status_code == 200
    assert "SYNAPS Verification Report" in response.text
    assert "Pdone" in response.text
