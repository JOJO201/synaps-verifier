from __future__ import annotations

import json
import threading
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List

from . import config
from .db import get_job, save_results, update_job, upsert_result
from .db import list_proteins
from .documents import SafeDocumentRetriever
from .example_data import get_example_manifest
from .exporters import export_results, export_static_report
from .followup import LocalFollowUpRunner
from .literature import SafeLiteratureRetriever
from .normalizer import build_packets, normalize_inputs
from .review_reasons import classify_review_reasons
from .schemas import LiteratureBundle, VerificationResult
from .verifier import HeuristicVerifier, SafeVerifier


@dataclass(frozen=True)
class WorkflowDecision:
    route: str
    fast_gate_decision: str
    needs_external_retrieval: bool
    needs_llm: bool


def start_job(job_id: str, manifest: Dict[str, str], verifier_mode: str) -> threading.Thread:
    thread = threading.Thread(
        target=run_job,
        kwargs={"job_id": job_id, "manifest": manifest, "verifier_mode": verifier_mode},
        daemon=True,
    )
    thread.start()
    return thread


def run_job(*, job_id: str, manifest: Dict[str, str], verifier_mode: str) -> List[VerificationResult]:
    existing_job = get_job(job_id)
    if existing_job and existing_job.get("status") == "cancel_requested":
        return _finalize_job(
            job_id=job_id,
            manifest=manifest,
            verifier_mode=verifier_mode,
            species=str(manifest.get("species", "")),
            packets_total=0,
            results=[],
            final_status="cancelled",
        )
    update_job(job_id, status="running", progress_current=0, progress_total=1, error_message="")
    try:
        input_mode = manifest["input_mode"]
        selected_tools = manifest["selected_tools"]
        species = str(manifest.get("species", ""))
        ref_dir = Path(manifest["ref_dir"])
        min_probabilities = manifest.get("min_probabilities") or {}

        if input_mode == "compiled":
            records = normalize_inputs(
                selected_tools=selected_tools,
                ref_dir=ref_dir,
                compiled_json=Path(manifest["compiled_json"]),
                enzyme_ids_path=_optional_path(manifest.get("enzyme_ids")),
            )
        elif input_mode == "example":
            example = get_example_manifest()
            compiled_example = example.get("compiled_json")
            if compiled_example and Path(compiled_example).exists():
                records = normalize_inputs(
                    selected_tools=selected_tools,
                    ref_dir=ref_dir,
                    compiled_json=Path(compiled_example),
                )
            else:
                records = normalize_inputs(
                    selected_tools=selected_tools,
                    ref_dir=ref_dir,
                    mapping_file=example["mapping_file"],
                    enzyme_ids_path=example["enzyme_ids"],
                    tool_files={tool: example[tool] for tool in selected_tools},
                    min_probabilities=min_probabilities,
                )
        else:
            records = normalize_inputs(
                selected_tools=selected_tools,
                ref_dir=ref_dir,
                mapping_file=Path(manifest["mapping_file"]),
                enzyme_ids_path=_optional_path(manifest.get("enzyme_ids")),
                tool_files={
                    tool: _optional_path(manifest.get("tool_files", {}).get(tool))
                    for tool in selected_tools
                },
                min_probabilities=min_probabilities,
            )

        packets = build_packets(records, selected_tools, species=species)
        min_tool_results = int(manifest.get("min_tool_results_per_protein", 1) or 1)
        if min_tool_results > 1:
            packets = [
                packet
                for packet in packets
                if _tool_result_count(packet) >= min_tool_results
            ]
        max_proteins = int(manifest.get("max_proteins", 0) or 0)
        if max_proteins > 0:
            packets = packets[:max_proteins]
        resume_completed = _manifest_bool(manifest, "resume_completed", False)
        existing_results = _load_existing_results(job_id) if resume_completed else []
        existing_by_protein = {result.protein_id: result for result in existing_results}
        results: List[VerificationResult] = list(existing_by_protein.values())
        packets_to_run = [
            packet for packet in packets if packet.protein_id not in existing_by_protein
        ]
        update_job(
            job_id,
            progress_current=len(results),
            progress_total=len(packets),
        )

        retriever = SafeLiteratureRetriever(mode=verifier_mode)
        document_retriever = SafeDocumentRetriever(mode=verifier_mode)
        preliminary_verifier = HeuristicVerifier()
        verifier = SafeVerifier(mode=verifier_mode)
        followup_runner = LocalFollowUpRunner(manifest)
        cancelled = False
        for offset, packet in enumerate(packets_to_run, start=1):
            if _cancel_requested(job_id):
                cancelled = True
                break
            index = len(existing_by_protein) + offset
            update_job(job_id, current_protein_id=packet.protein_id)
            preliminary_result = preliminary_verifier.verify(packet, LiteratureBundle())
            workflow = _workflow_decision(
                preliminary_result,
                verifier_mode=verifier_mode,
                force_llm=_manifest_bool(manifest, "force_llm_adjudication", False),
            )
            literature_bundle = LiteratureBundle()
            document_evidence = []
            if workflow.needs_external_retrieval:
                literature_bundle = retriever.retrieve_literature(packet)
                if _cancel_requested(job_id):
                    cancelled = True
                    break
                preliminary_result = preliminary_verifier.verify(packet, literature_bundle)
                document_evidence = document_retriever.retrieve_documents(packet, preliminary_result)
                if _cancel_requested(job_id):
                    cancelled = True
                    break
            if workflow.needs_llm:
                first_pass_result = verifier.verify(packet, literature_bundle, document_evidence)
            else:
                first_pass_result = preliminary_result
            _attach_workflow_metadata(
                first_pass_result,
                workflow=workflow,
                external_retrieval_used=workflow.needs_external_retrieval,
            )
            if _cancel_requested(job_id):
                cancelled = True
                break
            result = followup_runner.run(
                packet=packet,
                initial_result=first_pass_result,
                verifier=verifier,
                literature_bundle=literature_bundle,
                document_evidence=document_evidence,
            )
            result.input_metadata = packet.input_metadata
            _inherit_workflow_metadata(result, first_pass_result, workflow)
            result.review_reason_categories = classify_review_reasons(result.model_dump())
            results.append(result)
            upsert_result(job_id, result)
            update_job(job_id, progress_current=index, progress_total=len(packets))
            if _cancel_requested(job_id):
                cancelled = True
                break

        final_status = "cancelled" if cancelled else "completed"
        return _finalize_job(
            job_id,
            manifest=manifest,
            verifier_mode=verifier_mode,
            species=species,
            packets_total=len(packets),
            results=results,
            final_status=final_status,
        )
    except Exception as exc:  # noqa: BLE001
        update_job(job_id, status="failed", error_message=str(exc), current_protein_id="")
        raise


def _optional_path(path_value: str | None) -> Path | None:
    if not path_value:
        return None
    return Path(path_value)


def _workflow_decision(
    result: VerificationResult,
    *,
    verifier_mode: str,
    force_llm: bool,
) -> WorkflowDecision:
    if verifier_mode != "openai":
        return WorkflowDecision(
            route="local_heuristic_workflow",
            fast_gate_decision=_fast_gate_label(result),
            needs_external_retrieval=False,
            needs_llm=False,
        )
    if force_llm:
        return WorkflowDecision(
            route="forced_external_llm_adjudication",
            fast_gate_decision=_fast_gate_label(result),
            needs_external_retrieval=True,
            needs_llm=True,
        )
    if _is_fast_gate_seal(result):
        return WorkflowDecision(
            route="fast_gate_seal",
            fast_gate_decision="sealed_without_llm",
            needs_external_retrieval=False,
            needs_llm=False,
        )
    if _is_fast_gate_no_call(result):
        return WorkflowDecision(
            route="fast_gate_no_call",
            fast_gate_decision="no_call_without_llm",
            needs_external_retrieval=False,
            needs_llm=False,
        )
    return WorkflowDecision(
        route="external_knowledge_llm_adjudication",
        fast_gate_decision=_fast_gate_label(result),
        needs_external_retrieval=True,
        needs_llm=True,
    )


def _is_fast_gate_seal(result: VerificationResult) -> bool:
    if result.curation_decision != "SEAL":
        return False
    if result.final_call_type != "full_ec":
        return False
    if result.evidence_tier not in {"curated_homology", "homology_structure"}:
        return False
    if result.conflicting_evidence or result.document_conflicts or result.abstract_conflicts:
        return False
    return True


def _is_fast_gate_no_call(result: VerificationResult) -> bool:
    return (
        result.final_call_type == "not_an_enzyme"
        and result.confidence == "high"
        and result.curation_decision != "REVIEW"
    )


def _fast_gate_label(result: VerificationResult) -> str:
    if _is_fast_gate_seal(result):
        return "fast_seal_candidate"
    if _is_fast_gate_no_call(result):
        return "fast_no_call"
    if result.curation_decision == "REVIEW":
        return "needs_evidence_or_adjudication"
    if result.curation_decision == "REJECT":
        return "conflict_requires_adjudication"
    return "needs_adjudication"


def _attach_workflow_metadata(
    result: VerificationResult,
    *,
    workflow: WorkflowDecision,
    external_retrieval_used: bool,
) -> None:
    result.workflow_route = workflow.route
    result.fast_gate_decision = workflow.fast_gate_decision
    result.llm_adjudication_used = workflow.needs_llm
    result.external_retrieval_used = external_retrieval_used
    if workflow.needs_llm:
        result.decision_path.insert(
            0,
            "Workflow route: fast gate required external evidence and LLM adjudication.",
        )
    elif workflow.route.startswith("fast_gate"):
        result.decision_path.insert(
            0,
            f"Workflow route: {workflow.route}; deterministic evidence gates were sufficient.",
        )


def _inherit_workflow_metadata(
    result: VerificationResult,
    first_pass_result: VerificationResult,
    workflow: WorkflowDecision,
) -> None:
    if not result.workflow_route:
        result.workflow_route = first_pass_result.workflow_route or workflow.route
    if not result.fast_gate_decision:
        result.fast_gate_decision = first_pass_result.fast_gate_decision or workflow.fast_gate_decision
    result.external_retrieval_used = (
        result.external_retrieval_used or first_pass_result.external_retrieval_used
    )
    result.llm_adjudication_used = (
        result.llm_adjudication_used or first_pass_result.llm_adjudication_used
    )
    if result.followup_triggered and any(action.evidence_added for action in result.followup_actions):
        result.workflow_route = f"{result.workflow_route}+targeted_followup_reverification"


def _manifest_bool(manifest: Dict[str, str], key: str, default: bool = False) -> bool:
    value = manifest.get(key)
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() in {"1", "true", "yes", "on"}


def _load_existing_results(job_id: str) -> List[VerificationResult]:
    results: List[VerificationResult] = []
    for row in list_proteins(job_id, include_payload=True):
        payload = row.get("result_payload")
        if not payload:
            continue
        try:
            results.append(VerificationResult.model_validate(payload))
        except Exception:  # noqa: BLE001
            continue
    return results


def _cancel_requested(job_id: str) -> bool:
    job = get_job(job_id)
    return bool(job and job.get("status") == "cancel_requested")


def _tool_result_count(packet: object) -> int:
    return len(
        [
            summary
            for summary in getattr(packet, "tool_summaries", []) or []
            if summary.get("top_call") and summary.get("top_call") != "no_signal"
        ]
    )


def _finalize_job(
    job_id: str,
    *,
    manifest: Dict[str, str],
    verifier_mode: str,
    species: str,
    packets_total: int,
    results: List[VerificationResult],
    final_status: str,
) -> List[VerificationResult]:
    job_dir = Path(manifest["job_dir"])
    json_path, overview_tsv_path, *_ = export_results(
        job_dir,
        results,
        expert_reference_path=manifest.get("expert_reference"),
    )
    export_static_report(
        job_dir,
        {
            "id": job_id,
            "name": manifest.get("job_name", job_id),
            "species": species or "multispecies",
            "verifier_mode": verifier_mode,
            "expert_reference": manifest.get("expert_reference", ""),
        },
        results,
    )
    save_results(job_id, results)
    update_job(
        job_id,
        status=final_status,
        progress_current=len(results),
        progress_total=packets_total,
        result_json_path=str(json_path),
        result_tsv_path=str(overview_tsv_path),
        current_protein_id="",
        error_message=(
            f"Job stopped by user after {len(results)} completed protein(s)."
            if final_status == "cancelled"
            else ""
        ),
    )
    return results
