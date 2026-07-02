from __future__ import annotations

import csv
import json
import re
from html import escape
from pathlib import Path
from typing import Any, Iterable, Mapping

from .expert_reference import compare_to_expert, expert_summary, load_expert_reference
from .review_reasons import display_review_reasons
from .schemas import VerificationResult


def export_results(
    job_dir: Path,
    results: Iterable[VerificationResult],
    *,
    expert_reference_path: str | Path | None = None,
) -> tuple[Path, ...]:
    results = list(results)
    result_payloads = [result.model_dump(exclude_none=True) for result in results]
    expert_reference = load_expert_reference(
        expert_reference_path or _find_expert_reference(job_dir)
    )
    json_path = job_dir / "verification_results.json"
    overview_tsv_path = job_dir / "verification_overview.tsv"
    tool_tsv_path = job_dir / "verification_tool_analysis.tsv"
    literature_tsv_path = job_dir / "verification_literature.tsv"
    document_tsv_path = job_dir / "verification_documents.tsv"
    followup_tsv_path = job_dir / "verification_followup_actions.tsv"
    reaction_tsv_path = job_dir / "verification_reaction_evidence.tsv"
    domain_tsv_path = job_dir / "verification_domain_evidence.tsv"
    benchmark_tsv_path = job_dir / "verification_benchmark.tsv"
    expert_tsv_path = job_dir / "verification_expert_comparison.tsv"
    gem_tsv_path = job_dir / "verification_gem_reactions.tsv"
    nextflow_json_path = job_dir / "verification_nextflow_manifest.json"

    json_path.write_text(
        json.dumps(
            result_payloads,
            indent=2,
            ensure_ascii=False,
        )
    )

    with overview_tsv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "protein_id",
                "essentiality_call",
                "input_name",
                "input_description",
                "input_metadata",
                "display_result",
                "display_result_type",
                "specific_ec_candidates",
                "full_ec_result",
                "full_ec_result_type",
                "display_curation_decision",
                "final_call",
                "final_call_type",
                "status",
                "confidence",
                "verification_warning",
                "workflow_route",
                "fast_gate_decision",
                "llm_adjudication_used",
                "external_retrieval_used",
                "curation_decision",
                "curation_route",
                "curation_reason",
                "biological_call_status",
                "annotation_output_class",
                "evidence_tier",
                "reaction_check_status",
                "reaction_check_reason",
                    "reaction_evidence_summary",
                    "domain_evidence_summary",
                "evidence_provenance",
                "seal_reason_summary",
                "review_reason_categories",
                "decision_path",
                "recommended_next_actions",
                "initial_final_call",
                "initial_curation_decision",
                "initial_confidence",
                "initial_evidence_tier",
                "followup_triggered",
                "followup_summary",
                "followup_decision_change",
                "followup_round1_summary",
                "followup_added_evidence_summary",
                "followup_candidate_evidence_summary",
                "followup_seal_grade_evidence_summary",
                "followup_no_improvement_reasons",
                "followup_remaining_gates",
                "followup_round2_summary",
                "followup_round_summaries",
                "followup_completed_rounds",
                "followup_runtime_seconds",
                "followup_rerun_runtime_seconds",
                "literature_support_level",
                "abstract_support_summary",
                "document_support_summary",
                "final_decision_summary",
                "final_decision_reason",
                "decisive_evidence",
                "conflicting_evidence",
                "evidence_gaps",
                "confidence_reason",
                "abstract_conflicts",
                "abstract_gaps",
                "document_conflicts",
                "document_gaps",
                "overall_rationale",
            ],
        )
        writer.writeheader()
        for result in results:
            writer.writerow(
                {
                    "protein_id": result.protein_id,
                    "essentiality_call": str(
                        result.input_metadata.get("essentiality_call", "")
                    ),
                    "input_name": str(result.input_metadata.get("input_name", "")),
                    "input_description": str(
                        result.input_metadata.get("input_description", "")
                    ),
                    "input_metadata": json.dumps(
                        result.input_metadata,
                        ensure_ascii=False,
                        sort_keys=True,
                    ),
                    "display_result": _display_final_call(result.model_dump()),
                    "display_result_type": _display_final_call_type(result.model_dump()),
                    "specific_ec_candidates": _specific_ec_candidates_tsv(result.model_dump()),
                    "full_ec_result": _full_ec_result(result.model_dump()),
                    "full_ec_result_type": _full_ec_result_type(result.model_dump()),
                    "display_curation_decision": _display_curation_decision(result.model_dump()),
                    "final_call": result.final_call,
                    "final_call_type": result.final_call_type,
                    "status": result.status,
                    "confidence": result.confidence,
                    "verification_warning": result.verification_warning,
                    "workflow_route": result.workflow_route,
                    "fast_gate_decision": result.fast_gate_decision,
                    "llm_adjudication_used": result.llm_adjudication_used,
                    "external_retrieval_used": result.external_retrieval_used,
                    "curation_decision": result.curation_decision,
                    "curation_route": result.curation_route,
                    "curation_reason": result.curation_reason,
                    "biological_call_status": result.biological_call_status,
                    "annotation_output_class": _annotation_output_class(result.model_dump()),
                    "evidence_tier": result.evidence_tier,
                    "reaction_check_status": result.reaction_check_status,
                    "reaction_check_reason": result.reaction_check_reason,
                    "reaction_evidence_summary": _reaction_evidence_summary(result.model_dump()),
                    "domain_evidence_summary": _domain_evidence_summary(result.model_dump()),
                    "evidence_provenance": " | ".join(result.evidence_provenance),
                    "seal_reason_summary": result.seal_reason_summary,
                    "review_reason_categories": " | ".join(
                        display_review_reasons(result.model_dump(exclude_none=True))
                    ),
                    "decision_path": " -> ".join(result.decision_path),
                    "recommended_next_actions": " | ".join(result.recommended_next_actions),
                    "initial_final_call": result.initial_final_call,
                    "initial_curation_decision": result.initial_curation_decision,
                    "initial_confidence": result.initial_confidence,
                    "initial_evidence_tier": result.initial_evidence_tier,
                    "followup_triggered": result.followup_triggered,
                    "followup_summary": result.followup_summary,
                    "followup_decision_change": result.followup_decision_change,
                    "followup_round1_summary": result.followup_round1_summary,
                    "followup_added_evidence_summary": " | ".join(result.followup_added_evidence_summary),
                    "followup_candidate_evidence_summary": " | ".join(result.followup_candidate_evidence_summary),
                    "followup_seal_grade_evidence_summary": " | ".join(result.followup_seal_grade_evidence_summary),
                    "followup_no_improvement_reasons": " | ".join(result.followup_no_improvement_reasons),
                    "followup_remaining_gates": " | ".join(result.followup_remaining_gates),
                    "followup_round2_summary": result.followup_round2_summary,
                    "followup_round_summaries": " | ".join(result.followup_round_summaries),
                    "followup_completed_rounds": result.followup_completed_rounds,
                    "followup_runtime_seconds": result.followup_runtime_seconds,
                    "followup_rerun_runtime_seconds": result.followup_rerun_runtime_seconds,
                    "literature_support_level": result.literature_support_level,
                    "abstract_support_summary": result.abstract_support_summary,
                    "document_support_summary": result.document_support_summary,
                    "final_decision_summary": result.final_decision_summary,
                    "final_decision_reason": result.final_decision_reason,
                    "decisive_evidence": " | ".join(result.decisive_evidence),
                    "conflicting_evidence": " | ".join(result.conflicting_evidence),
                    "evidence_gaps": " | ".join(result.evidence_gaps),
                    "confidence_reason": result.confidence_reason,
                    "abstract_conflicts": " | ".join(result.abstract_conflicts),
                    "abstract_gaps": " | ".join(result.abstract_gaps),
                    "document_conflicts": " | ".join(result.document_conflicts),
                    "document_gaps": " | ".join(result.document_gaps),
                    "overall_rationale": result.overall_rationale,
                }
            )

    with tool_tsv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "protein_id",
                "tool",
                "tool_top_call",
                "tool_verdict",
                "tool_supports_final_call",
                "tool_key_metrics",
                "tool_analysis_summary",
                "tool_strengths",
                "tool_limitations",
                "tool_reasoning",
            ],
        )
        writer.writeheader()
        for result in results:
            for verdict in result.tool_verdicts:
                writer.writerow(
                    {
                        "protein_id": result.protein_id,
                        "tool": verdict.tool,
                        "tool_top_call": verdict.tool_top_call,
                        "tool_verdict": verdict.tool_verdict,
                        "tool_supports_final_call": verdict.tool_supports_final_call,
                        "tool_key_metrics": _format_metrics(
                            verdict.tool_key_metrics.model_dump(exclude_none=True)
                        ),
                        "tool_analysis_summary": verdict.tool_analysis_summary,
                        "tool_strengths": " | ".join(verdict.tool_strengths),
                        "tool_limitations": " | ".join(verdict.tool_limitations),
                        "tool_reasoning": verdict.tool_reasoning,
                    }
                )

    with followup_tsv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "protein_id",
                "action_type",
                "round_number",
                "status",
                "trigger",
                "input_source",
                "evidence_added",
                "summary",
                "next_tool_if_unresolved",
                "command_summary",
                "exit_code",
                "runtime_seconds",
                "output_files",
                "new_hits_count",
                "top_hit_summary",
                "rerun_profile",
                "rerun_profile_reason",
                "rerun_parameters",
                "llm_feedback_used",
            ],
        )
        writer.writeheader()
        for result in results:
            for action in result.followup_actions:
                writer.writerow(
                    {
                        "protein_id": result.protein_id,
                        "action_type": action.action_type,
                        "round_number": action.round_number,
                        "status": action.status,
                        "trigger": action.trigger,
                        "input_source": action.input_source,
                        "evidence_added": action.evidence_added,
                        "summary": action.summary,
                        "next_tool_if_unresolved": action.next_tool_if_unresolved,
                        "command_summary": action.command_summary,
                        "exit_code": action.exit_code,
                        "runtime_seconds": action.runtime_seconds,
                        "output_files": " | ".join(action.output_files),
                        "new_hits_count": action.new_hits_count,
                        "top_hit_summary": action.top_hit_summary,
                        "rerun_profile": action.rerun_profile,
                        "rerun_profile_reason": action.rerun_profile_reason,
                        "rerun_parameters": json.dumps(action.rerun_parameters, sort_keys=True),
                        "llm_feedback_used": " | ".join(action.llm_feedback_used),
                    }
                )

    with reaction_tsv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "protein_id",
                "ec_id",
                "ec_name",
                "rhea_ids",
                "reaction_equations",
                "substrates",
                "cofactors",
                "active_site_motifs",
                "support_types",
                "evidence_source",
                "evidence_summary",
            ],
        )
        writer.writeheader()
        for result in results:
            for reaction in result.reaction_evidence:
                writer.writerow(
                    {
                        "protein_id": result.protein_id,
                        "ec_id": reaction.ec_id,
                        "ec_name": reaction.ec_name,
                        "rhea_ids": " | ".join(reaction.rhea_ids),
                        "reaction_equations": " | ".join(reaction.reaction_equations),
                        "substrates": " | ".join(reaction.substrates),
                        "cofactors": " | ".join(reaction.cofactors),
                        "active_site_motifs": " | ".join(reaction.active_site_motifs),
                        "support_types": " | ".join(reaction.support_types),
                        "evidence_source": reaction.evidence_source,
                        "evidence_summary": reaction.evidence_summary,
                    }
                )

    with domain_tsv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "protein_id",
                "source",
                "domain_id",
                "domain_name",
                "evidence_type",
                "supports_final_call",
                "active_site_motifs",
                "catalytic_residue_hints",
                "evidence_summary",
            ],
        )
        writer.writeheader()
        for result in results:
            for domain in result.domain_evidence:
                writer.writerow(
                    {
                        "protein_id": result.protein_id,
                        "source": domain.source,
                        "domain_id": domain.domain_id,
                        "domain_name": domain.domain_name,
                        "evidence_type": domain.evidence_type,
                        "supports_final_call": domain.supports_final_call,
                        "active_site_motifs": " | ".join(domain.active_site_motifs),
                        "catalytic_residue_hints": " | ".join(domain.catalytic_residue_hints),
                        "evidence_summary": domain.evidence_summary,
                    }
                )

    with benchmark_tsv_path.open("w", encoding="utf-8", newline="") as handle:
        metrics = {
            **_benchmark_metrics(result_payloads),
            **expert_summary(result_payloads, expert_reference),
            **_review_reason_metrics(result_payloads),
        }
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=["metric", "value"])
        writer.writeheader()
        for key, value in metrics.items():
            writer.writerow({"metric": key, "value": value})

    with expert_tsv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "protein_id",
                "expert_expected_call",
                "expert_expected_decision",
                "predicted_call",
                "predicted_decision",
                "expert_match_status",
                "expert_notes",
            ],
        )
        writer.writeheader()
        for result in result_payloads:
            comparison = compare_to_expert(result, expert_reference)
            writer.writerow(
                {
                    **comparison,
                    "predicted_call": _display_final_call(result),
                    "predicted_decision": _display_curation_decision(result),
                }
            )

    with gem_tsv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "protein_id",
                "gene_id",
                "final_ec",
                "rhea_ids",
                "candidate_reaction",
                "reaction_confidence",
                "should_include_in_gem",
                "gem_action",
                "curation_decision",
                "evidence_tier",
                "notes",
            ],
        )
        writer.writeheader()
        for result in results:
            payload = result.model_dump(exclude_none=True)
            writer.writerow(_gem_row(payload))

    nextflow_json_path.write_text(
        json.dumps(
            {
                "schema": "synaps_verifier_nextflow_manifest_v1",
                "results": [_nextflow_record(result.model_dump(exclude_none=True)) for result in results],
            },
            indent=2,
            ensure_ascii=False,
        )
    )

    with literature_tsv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "protein_id",
                "title",
                "url",
                "source",
                "evidence_type",
                "query_used",
                "abstract_excerpt",
            ],
        )
        writer.writeheader()
        for result in results:
            for item in result.literature_evidence:
                writer.writerow(
                    {
                        "protein_id": result.protein_id,
                        "title": item.title,
                        "url": item.url,
                        "source": item.source,
                        "evidence_type": item.evidence_type,
                        "query_used": item.query_used,
                        "abstract_excerpt": item.abstract_excerpt,
                    }
                )

    with document_tsv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "protein_id",
                "title",
                "url",
                "source",
                "document_type",
                "query_used",
                "support_level",
                "function_claim",
                "conclusion_excerpt",
            ],
        )
        writer.writeheader()
        for result in results:
            for item in result.document_evidence:
                writer.writerow(
                    {
                        "protein_id": result.protein_id,
                        "title": item.title,
                        "url": item.url,
                        "source": item.source,
                        "document_type": item.document_type,
                        "query_used": item.query_used,
                        "support_level": item.support_level,
                        "function_claim": item.function_claim,
                        "conclusion_excerpt": item.conclusion_excerpt,
                    }
                )

    return (
        json_path,
        overview_tsv_path,
        tool_tsv_path,
        literature_tsv_path,
        document_tsv_path,
        followup_tsv_path,
        expert_tsv_path,
    )


def _format_metrics(metrics: dict) -> str:
    clean_pairs = [f"{key}={value}" for key, value in metrics.items() if value is not None]
    return ", ".join(clean_pairs)


def _find_expert_reference(job_dir: Path) -> Path | None:
    input_dir = job_dir / "inputs"
    if not input_dir.exists():
        return None
    for pattern in ("*expert*.tsv", "*expert*.csv", "*manual*.tsv", "*manual*.csv"):
        matches = sorted(input_dir.glob(pattern))
        if matches:
            return matches[0]
    return None


def _expert_reference_from_job(job: Mapping[str, Any]) -> str | Path | None:
    manifest = job.get("input_manifest") or {}
    if isinstance(manifest, str):
        try:
            manifest = json.loads(manifest)
        except json.JSONDecodeError:
            manifest = {}
    if isinstance(manifest, Mapping):
        return job.get("expert_reference") or manifest.get("expert_reference")
    return job.get("expert_reference")


def _review_reason_counts(results: list[dict]) -> dict[str, int]:
    counts: dict[str, int] = {}
    for result in results:
        for label in display_review_reasons(result):
            counts[label] = counts.get(label, 0) + 1
    return counts


def _review_reason_rows(results: list[dict]) -> str:
    counts = _review_reason_counts(results)
    if not counts:
        return '<tr><td colspan="2" class="muted">No REVIEW reason categories recorded.</td></tr>'
    return "\n".join(
        f"<tr><td>{_h(label)}</td><td>{count}</td></tr>"
        for label, count in sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    )


def _review_reason_metrics(results: list[dict]) -> dict[str, int]:
    metrics: dict[str, int] = {}
    for label, count in _review_reason_counts(results).items():
        key = "review_reason_" + re.sub(r"[^a-z0-9]+", "_", label.lower()).strip("_")
        metrics[key] = count
    return metrics


def _representative_case_rows(results: list[dict]) -> str:
    selected: list[tuple[str, dict, str]] = []

    def add(case_type: str, predicate: Any, reason: str) -> None:
        if len(selected) >= 5:
            return
        selected_ids = {item[1].get("protein_id") for item in selected}
        for result in results:
            if result.get("protein_id") in selected_ids:
                continue
            if predicate(result):
                selected.append((case_type, result, reason))
                break

    add(
        "Sealed full EC",
        lambda result: _display_curation_decision(result) == "SEAL"
        and _display_final_call_type(result) == "full_ec",
        "Shows what evidence is strong enough to accept as a sealed enzyme call.",
    )
    add(
        "Follow-up changed decision",
        lambda result: result.get("followup_decision_change")
        not in {None, "", "not_triggered", "no_change"},
        "Shows whether local follow-up evidence changed the verifier outcome.",
    )
    add(
        "Candidate full EC",
        lambda result: _display_curation_decision(result) == "REVIEW"
        and _display_final_call_type(result) == "full_ec",
        "Shows a specific EC proposal that still needs biological confirmation.",
    )
    add(
        "Family-level only",
        lambda result: _annotation_output_class(result) == "family_level_function",
        "Shows broad enzyme-family evidence that should not be upgraded to a full EC.",
    )
    add(
        "Unresolved REVIEW",
        lambda result: _display_curation_decision(result) == "REVIEW",
        "Shows the missing evidence categories driving the next action.",
    )

    if not selected:
        return '<tr><td colspan="5" class="muted">No representative cases available.</td></tr>'
    rows = []
    for case_type, result, reason in selected:
        protein = _h(result.get("protein_id"))
        rows.append(
            "<tr>"
            f"<td>{_h(case_type)}</td>"
            f"<td><a href=\"#{_anchor(protein)}\">{protein}</a></td>"
            f"<td>{_decision_chip(_display_curation_decision(result))}</td>"
            f"<td>{_h(_display_final_call(result))}</td>"
            f"<td>{_h(reason)}</td>"
            "</tr>"
        )
    return "\n".join(rows)


def export_static_report(
    job_dir: Path,
    job: Mapping[str, Any],
    results: Iterable[VerificationResult | Mapping[str, Any]],
) -> Path:
    """Write a self-contained static HTML report for sharing/demo use."""
    payload = [_as_dict(result) for result in results]
    html_path = job_dir / "verification_static_report.html"
    html_path.write_text(
        _render_static_report(job=job, results=payload),
        encoding="utf-8",
    )
    return html_path


def _as_dict(result: VerificationResult | Mapping[str, Any]) -> dict:
    if hasattr(result, "model_dump"):
        return result.model_dump(exclude_none=True)  # type: ignore[no-any-return]
    return dict(result)


def _render_static_report(*, job: Mapping[str, Any], results: list[dict]) -> str:
    job_name = _h(job.get("name") or job.get("id") or "SYNAPS verification job")
    job_id = _h(job.get("id") or "")
    species = _h(job.get("species") or "multispecies")
    verifier_mode = _h(job.get("verifier_mode") or "")
    counts = _decision_counts(results)
    class_counts = _annotation_class_counts(results)
    runtime_metrics = _runtime_metrics(results)
    benchmark_metrics = _benchmark_metrics(results)
    expert_reference = load_expert_reference(_expert_reference_from_job(job))
    expert_metrics = expert_summary(results, expert_reference)
    review_reason_rows = _review_reason_rows(results)
    representative_case_rows = _representative_case_rows(results)
    overview_rows = "\n".join(_overview_row(result) for result in results)
    detail_sections = "\n".join(_protein_section(result) for result in results)
    return f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>{job_name} | SYNAPS Static Verification Report</title>
  <style>
    :root {{
      --ink: #102135;
      --muted: #5b6d80;
      --line: #dbe6f0;
      --blue: #163a63;
      --green-bg: #e9f8ef;
      --green: #13663d;
      --amber-bg: #fff3dd;
      --amber: #8b5b00;
      --red-bg: #fff1f0;
      --red: #8c2f24;
    }}
    body {{
      margin: 0;
      font-family: Avenir Next, Helvetica Neue, Arial, sans-serif;
      color: var(--ink);
      background: linear-gradient(180deg, #eef5fb 0%, #f9fbfd 100%);
    }}
    .wrap {{ width: min(1180px, calc(100% - 36px)); margin: 0 auto; }}
    header {{ padding: 34px 0 22px; }}
    h1 {{ margin: 0; font-size: clamp(2.2rem, 5vw, 4.2rem); letter-spacing: -0.05em; line-height: 0.98; }}
    h2 {{ margin: 34px 0 14px; font-size: 1.35rem; }}
    h3 {{ margin: 0 0 10px; }}
    a {{ color: #2e6fb2; }}
    .hero, .panel, .protein-card {{
      background: rgba(255,255,255,0.94);
      border: 1px solid var(--line);
      border-radius: 24px;
      box-shadow: 0 16px 42px rgba(13,44,80,0.08);
    }}
    .hero {{ padding: 28px; }}
    .subhead {{ color: var(--muted); font-size: 1.05rem; line-height: 1.55; max-width: 820px; }}
    .meta, .cards, .summary-strip, .evidence-grid, .check-grid {{ display: grid; gap: 12px; }}
    .meta {{ grid-template-columns: repeat(auto-fit, minmax(160px, 1fr)); margin-top: 20px; }}
    .meta div, .summary-strip div {{
      padding: 14px;
      border: 1px solid var(--line);
      border-radius: 16px;
      background: #fff;
    }}
    .label {{ display: block; color: var(--muted); font-size: 0.78rem; font-weight: 800; text-transform: uppercase; letter-spacing: 0.06em; margin-bottom: 6px; }}
    .cards {{ grid-template-columns: repeat(auto-fit, minmax(180px, 1fr)); margin: 18px 0; }}
    .card {{ padding: 18px; border-radius: 18px; border: 1px solid var(--line); background: #fff; }}
    .card strong {{ font-size: 2rem; }}
    .panel {{ padding: 20px; margin: 20px 0; }}
    table {{ width: 100%; border-collapse: collapse; background: #fff; border-radius: 18px; overflow: hidden; }}
    th, td {{ padding: 12px; border-bottom: 1px solid #e5edf5; text-align: left; vertical-align: top; }}
    th {{ color: var(--muted); font-size: 0.78rem; text-transform: uppercase; letter-spacing: 0.05em; }}
    .chip {{ display: inline-block; padding: 5px 9px; border-radius: 999px; font-weight: 800; font-size: 0.82rem; text-transform: uppercase; }}
    .seal {{ background: var(--green-bg); color: var(--green); }}
    .review {{ background: var(--amber-bg); color: var(--amber); }}
    .reject {{ background: var(--red-bg); color: var(--red); }}
    .protein-card {{ padding: 24px; margin: 26px 0; }}
    .protein-head {{ display: flex; justify-content: space-between; gap: 16px; flex-wrap: wrap; align-items: flex-start; }}
    .protein-head h2 {{ margin: 0; font-size: 1.8rem; }}
    .summary-strip {{ grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); margin: 18px 0; }}
    .decision-tree {{ display: grid; grid-template-columns: repeat(5, minmax(145px, 1fr)); gap: 10px; margin: 16px 0; }}
    .tree-node {{ border: 1px solid var(--line); border-radius: 16px; padding: 13px; background: #fbfdff; min-height: 96px; }}
    .tree-node span {{ color: var(--muted); font-size: 0.72rem; font-weight: 800; text-transform: uppercase; }}
    .tree-node strong {{ display: block; margin: 7px 0; }}
    .decision-path {{ counter-reset: step; list-style: none; padding: 0; margin: 10px 0; }}
    .decision-path li {{ counter-increment: step; margin: 9px 0; padding: 10px 12px 10px 42px; border: 1px solid var(--line); border-radius: 13px; background: #fff; position: relative; }}
    .decision-path li::before {{ content: counter(step); position: absolute; left: 12px; top: 10px; width: 21px; height: 21px; border-radius: 50%; background: var(--blue); color: white; display: grid; place-items: center; font-size: 0.75rem; font-weight: 800; }}
    .evidence-grid, .check-grid {{ grid-template-columns: repeat(auto-fit, minmax(230px, 1fr)); }}
    .mini-card {{ border: 1px solid var(--line); border-radius: 16px; padding: 15px; background: #fff; }}
    .mini-card ul {{ padding-left: 18px; margin-bottom: 0; }}
    .muted {{ color: var(--muted); }}
    .source {{ border: 1px solid var(--line); border-radius: 14px; padding: 13px; margin: 10px 0; background: #fbfdff; }}
    .source small {{ color: var(--muted); font-weight: 700; }}
    .source-conclusion, .external-summary {{ border: 1px solid var(--line); border-radius: 13px; padding: 12px; background: #fff; margin: 10px 0; }}
    .source-conclusion span, .external-summary span {{ display: block; color: #2e6fb2; font-size: 0.72rem; font-weight: 800; text-transform: uppercase; letter-spacing: 0.06em; margin-bottom: 5px; }}
    .source-conclusion p, .external-summary p {{ margin: 0; }}
    .followup-flow {{ display: grid; grid-template-columns: repeat(3, minmax(160px, 1fr)); gap: 10px; margin: 14px 0; }}
    .followup-card {{ border: 1px solid var(--line); border-radius: 14px; padding: 12px; background: #fff; margin: 8px 0; }}
    .followup-card.succeeded {{ border-color: #bfe6ce; background: #f4fbf7; }}
    .followup-card.skipped, .followup-card.unavailable {{ border-color: #f2d9a7; background: #fffaf0; }}
    .followup-card.failed {{ border-color: #f4c7c3; background: #fff8f7; }}
    @media (max-width: 820px) {{ .decision-tree, .followup-flow {{ grid-template-columns: 1fr; }} }}
    @media print {{ body {{ background: #fff; }} .protein-card, .panel, .hero {{ box-shadow: none; break-inside: avoid; }} }}
  </style>
</head>
<body>
  <div class="wrap">
    <header>
      <div class="hero">
        <h1>SYNAPS Verification Report</h1>
        <p class="subhead">Static, shareable snapshot of the protein function verification results. This file contains the final calls, curation decisions, evidence tiers, decision paths, tool analysis, and external knowledge evidence.</p>
        <div class="meta">
          <div><span class="label">Job</span><strong>{job_name}</strong></div>
          <div><span class="label">Job ID</span><strong>{job_id}</strong></div>
          <div><span class="label">Species</span><strong>{species}</strong></div>
          <div><span class="label">Verifier</span><strong>{verifier_mode}</strong></div>
        </div>
      </div>
    </header>
    <section class="cards">
      <div class="card"><span class="label">Proteins</span><strong>{len(results)}</strong></div>
      <div class="card"><span class="label">SEAL</span><strong>{counts.get("SEAL", 0)}</strong></div>
      <div class="card"><span class="label">REVIEW</span><strong>{counts.get("REVIEW", 0)}</strong></div>
      <div class="card"><span class="label">REJECT</span><strong>{counts.get("REJECT", 0)}</strong></div>
      <div class="card"><span class="label">Sealed EC</span><strong>{class_counts.get("sealed_ec", 0)}</strong></div>
      <div class="card"><span class="label">Candidate EC</span><strong>{class_counts.get("candidate_ec", 0)}</strong></div>
      <div class="card"><span class="label">Family-level</span><strong>{class_counts.get("family_level_function", 0)}</strong></div>
      <div class="card"><span class="label">REVIEW → SEAL</span><strong>{runtime_metrics["review_to_seal"]}</strong></div>
      <div class="card"><span class="label">Local rerun time</span><strong>{runtime_metrics["total_rerun_seconds"]}s</strong><p class="muted">avg {runtime_metrics["avg_rerun_seconds"]}s/protein</p></div>
      <div class="card"><span class="label">Cache hits</span><strong>{runtime_metrics["cache_hits"]}</strong></div>
      <div class="card"><span class="label">Fast-gated</span><strong>{runtime_metrics["fast_gate_outputs"]}</strong></div>
      <div class="card"><span class="label">LLM adjudications</span><strong>{runtime_metrics["llm_adjudications"]}</strong></div>
      <div class="card"><span class="label">External retrievals</span><strong>{runtime_metrics["external_retrievals"]}</strong></div>
      <div class="card"><span class="label">Expert compared</span><strong>{expert_metrics["expert_compared_proteins"]}</strong><p class="muted">{expert_metrics["expert_match_rate_percent"]}% match rate</p></div>
      <div class="card"><span class="label">False upgrades</span><strong>{expert_metrics["expert_false_upgrades"]}</strong></div>
    </section>
    <section class="panel">
      <h2>Measurable Improvement Summary</h2>
      <div class="cards">
        <div class="card"><span class="label">Raw SYNAPS full EC</span><strong>{benchmark_metrics["raw_synaps_full_ec_candidates"]}/{benchmark_metrics["total_proteins"]}</strong></div>
        <div class="card"><span class="label">Verifier full EC</span><strong>{benchmark_metrics["verifier_full_ec_outputs"]}</strong><p class="muted">{benchmark_metrics["full_ec_rate_percent"]}% of proteins</p></div>
        <div class="card"><span class="label">Sealed full EC</span><strong>{benchmark_metrics["sealed_full_ec_outputs"]}</strong><p class="muted">{benchmark_metrics["sealed_rate_percent"]}% sealed</p></div>
        <div class="card"><span class="label">Candidate full EC</span><strong>{benchmark_metrics["candidate_full_ec_outputs"]}</strong></div>
        <div class="card"><span class="label">REVIEW → SEAL</span><strong>{benchmark_metrics["review_to_seal_after_followup"]}</strong><p class="muted">{benchmark_metrics["followup_lift_rate_percent"]}% of follow-up triggered</p></div>
        <div class="card"><span class="label">No full EC → full EC</span><strong>{benchmark_metrics["raw_no_full_to_final_full"]}</strong></div>
      </div>
    </section>
    <section class="panel">
      <h2>REVIEW Reason Breakdown</h2>
      <p class="muted">These categories explain why proteins remain REVIEW instead of SEAL, so the next action can target the missing evidence rather than simply re-running everything.</p>
      <table>
        <thead><tr><th>Reason</th><th>Proteins</th></tr></thead>
        <tbody>{review_reason_rows}</tbody>
      </table>
    </section>
    <section class="panel">
      <h2>Expert Comparison</h2>
      <div class="cards">
        <div class="card"><span class="label">Reference provided</span><strong>{expert_metrics["expert_reference_provided"]}</strong></div>
        <div class="card"><span class="label">Reference rows</span><strong>{expert_metrics["expert_reference_total"]}</strong></div>
        <div class="card"><span class="label">Compared proteins</span><strong>{expert_metrics["expert_compared_proteins"]}</strong></div>
        <div class="card"><span class="label">Matches</span><strong>{expert_metrics["expert_matches"]}</strong></div>
        <div class="card"><span class="label">Mismatches</span><strong>{expert_metrics["expert_mismatches"]}</strong></div>
        <div class="card"><span class="label">False upgrades</span><strong>{expert_metrics["expert_false_upgrades"]}</strong></div>
      </div>
      <p class="muted">Upload Helen's manual TSV/CSV to make this section quantitative; without a reference it reports no-reference rather than guessing.</p>
    </section>
    <section class="panel">
      <h2>Representative Cases</h2>
      <p class="muted">A small set of examples to make the dashboard easier to present: sealed calls, candidate calls, family-level calls, follow-up cases, and unresolved REVIEW cases.</p>
      <table>
        <thead><tr><th>Case type</th><th>Protein</th><th>Decision</th><th>Primary EC / candidates</th><th>Why it matters</th></tr></thead>
        <tbody>{representative_case_rows}</tbody>
      </table>
    </section>
    <section class="panel">
      <h2>Results Overview</h2>
      <table>
        <thead>
          <tr><th>Protein</th><th>Curation</th><th>Biological status</th><th>Output class</th><th>Primary EC / candidates</th><th>Follow-up / rerun</th><th>Confidence</th><th>Summary</th></tr>
        </thead>
        <tbody>{overview_rows}</tbody>
      </table>
    </section>
    <section>
      <h2>Protein Details</h2>
      {detail_sections}
    </section>
  </div>
</body>
</html>
"""


def _decision_counts(results: list[dict]) -> dict[str, int]:
    counts = {"SEAL": 0, "REVIEW": 0, "REJECT": 0}
    for result in results:
        decision = _display_curation_decision(result)
        counts[decision] = counts.get(decision, 0) + 1
    return counts


def _annotation_class_counts(results: list[dict]) -> dict[str, int]:
    counts = {
        "sealed_ec": 0,
        "candidate_ec": 0,
        "family_level_function": 0,
        "no_reliable_enzyme_call": 0,
        "rejected_candidate": 0,
    }
    for result in results:
        output_class = _annotation_output_class(result)
        counts[output_class] = counts.get(output_class, 0) + 1
    return counts


def _runtime_metrics(results: list[dict]) -> dict[str, float | int]:
    rerun_action_types = {
        "blast_rerun",
        "trembl_blast_rerun",
        "diamond_rerun",
        "kofamscan_scan",
        "foldseek_rerun",
        "folddisco_rerun",
    }
    rerun_actions = [
        action
        for result in results
        for action in result.get("followup_actions", []) or []
        if action.get("action_type") in rerun_action_types
        and action.get("status") in {"succeeded", "skipped"}
    ]
    total_rerun_seconds = round(
        sum(float(action.get("runtime_seconds") or 0) for action in rerun_actions),
        3,
    )
    cache_hits = sum(
        1
        for action in rerun_actions
        if "cached" in str(action.get("summary") or "").lower()
        or float(action.get("runtime_seconds") or 0) == 0.0
    )
    review_to_seal = sum(
        1
        for result in results
        if result.get("initial_curation_decision") == "REVIEW"
        and result.get("curation_decision") == "SEAL"
    )
    return {
        "total_rerun_seconds": total_rerun_seconds,
        "avg_rerun_seconds": round(total_rerun_seconds / len(results), 3) if results else 0.0,
        "cache_hits": cache_hits,
        "review_to_seal": review_to_seal,
        "fast_gate_outputs": sum(
            1 for result in results if str(result.get("workflow_route") or "").startswith("fast_gate")
        ),
        "llm_adjudications": sum(1 for result in results if result.get("llm_adjudication_used")),
        "external_retrievals": sum(1 for result in results if result.get("external_retrieval_used")),
    }


def _reaction_evidence_summary(result: dict) -> str:
    evidence = result.get("reaction_evidence") or []
    summaries: list[str] = []
    for item in evidence[:3]:
        ec_id = item.get("ec_id") or ""
        equation = (item.get("reaction_equations") or [""])[0]
        rhea = ", ".join(str(value) for value in item.get("rhea_ids") or [])
        parts = [part for part in [ec_id, f"Rhea {rhea}" if rhea else "", equation] if part]
        if parts:
            summaries.append(": ".join(parts[:2]) if len(parts) == 2 else " | ".join(parts))
    return " || ".join(summaries)


def _domain_evidence_summary(result: dict) -> str:
    evidence = result.get("domain_evidence") or []
    summaries: list[str] = []
    for item in evidence[:4]:
        label = item.get("domain_id") or item.get("domain_name") or item.get("evidence_type")
        if label:
            summaries.append(str(label))
    return " | ".join(summaries)


def _benchmark_metrics(results: list[dict]) -> dict[str, int | float]:
    raw_full = [result for result in results if _raw_has_full_ec(result)]
    raw_broad = [
        result for result in results if not _raw_has_full_ec(result) and _raw_has_broad_signal(result)
    ]
    final_full = [
        result for result in results if _display_final_call_type(result) == "full_ec"
    ]
    sealed_full = [
        result for result in final_full if _display_curation_decision(result) == "SEAL"
    ]
    followup_triggered = [result for result in results if result.get("followup_triggered")]
    review_to_seal = [
        result
        for result in results
        if result.get("initial_curation_decision") == "REVIEW"
        and _display_curation_decision(result) == "SEAL"
    ]
    total = len(results)
    return {
        "total_proteins": total,
        "raw_synaps_full_ec_candidates": len(raw_full),
        "raw_synaps_partial_or_broad_candidates": len(raw_broad),
        "raw_synaps_no_enzyme_candidate": max(total - len(raw_full) - len(raw_broad), 0),
        "verifier_full_ec_outputs": len(final_full),
        "sealed_full_ec_outputs": len(sealed_full),
        "candidate_full_ec_outputs": len(final_full) - len(sealed_full),
        "seal_count": sum(1 for result in results if _display_curation_decision(result) == "SEAL"),
        "review_count": sum(1 for result in results if _display_curation_decision(result) == "REVIEW"),
        "reject_count": sum(1 for result in results if _display_curation_decision(result) == "REJECT"),
        "review_to_seal_after_followup": len(review_to_seal),
        "raw_no_full_to_final_full": len([result for result in final_full if not _raw_has_full_ec(result)]),
        "raw_full_still_review": len(
            [result for result in raw_full if _display_curation_decision(result) == "REVIEW"]
        ),
        "followup_triggered": len(followup_triggered),
        "followup_with_new_evidence": len(
            [
                result
                for result in results
                if any(action.get("evidence_added") for action in result.get("followup_actions", []) or [])
            ]
        ),
        "full_ec_rate_percent": _pct(len(final_full), total),
        "sealed_rate_percent": _pct(len(sealed_full), total),
        "followup_lift_rate_percent": _pct(len(review_to_seal), len(followup_triggered)),
    }


def _raw_has_full_ec(result: dict) -> bool:
    return any(_looks_like_full_ec(str(candidate)) for candidate in result.get("candidate_calls") or [])


def _raw_has_broad_signal(result: dict) -> bool:
    for candidate in result.get("candidate_calls") or []:
        text = str(candidate)
        if text == "enzyme_unspecified" or ("-" in text and text != "not_an_enzyme"):
            return True
    for verdict in result.get("tool_verdicts") or []:
        top_call = str(verdict.get("tool_top_call") or "").lower()
        if "activity" in top_call or "enzyme" in top_call:
            return True
    return False


def _pct(numerator: int, denominator: int) -> float:
    return round((numerator / denominator) * 100, 1) if denominator else 0.0


def _gem_row(result: dict) -> dict[str, str]:
    reactions = result.get("reaction_evidence") or []
    rhea_ids = []
    equations = []
    for reaction in reactions:
        rhea_ids.extend(str(item) for item in reaction.get("rhea_ids") or [])
        equations.extend(str(item) for item in reaction.get("reaction_equations") or [])
    final_ec = _display_final_call(result) if _display_final_call_type(result) == "full_ec" else ""
    decision = _display_curation_decision(result)
    reaction_supported = result.get("reaction_check_status") == "supported"
    should_include = "yes" if decision == "SEAL" and final_ec and reaction_supported else "review" if final_ec else "no"
    if should_include == "yes":
        action = "include_as_high_confidence_gene_reaction_association"
        confidence = "high"
    elif should_include == "review":
        action = "curator_review_before_GEM_inclusion"
        confidence = "medium" if result.get("confidence") == "high" else str(result.get("confidence") or "low")
    else:
        action = "do_not_include_without_new_evidence"
        confidence = "low"
    return {
        "protein_id": str(result.get("protein_id") or ""),
        "gene_id": str(result.get("protein_id") or ""),
        "final_ec": final_ec,
        "rhea_ids": " | ".join(dict.fromkeys(rhea_ids)),
        "candidate_reaction": " | ".join(dict.fromkeys(equations[:3])),
        "reaction_confidence": confidence,
        "should_include_in_gem": should_include,
        "gem_action": action,
        "curation_decision": decision,
        "evidence_tier": str(result.get("evidence_tier") or "insufficient"),
        "notes": str(result.get("seal_reason_summary") or result.get("final_decision_summary") or ""),
    }


def _nextflow_record(result: dict) -> dict:
    return {
        "protein_id": result.get("protein_id"),
        "final_call": _display_final_call(result),
        "final_call_type": _display_final_call_type(result),
        "curation_decision": _display_curation_decision(result),
        "biological_call_status": _display_biological_status(result),
        "annotation_output_class": _annotation_output_class(result),
        "confidence": result.get("confidence"),
        "reaction_check_status": result.get("reaction_check_status"),
        "evidence_tier": result.get("evidence_tier"),
        "rhea_ids": [
            item
            for reaction in result.get("reaction_evidence", []) or []
            for item in reaction.get("rhea_ids", []) or []
        ],
        "recommended_next_actions": result.get("recommended_next_actions") or [],
        "followup_decision_change": result.get("followup_decision_change") or "not_triggered",
        "workflow_route": result.get("workflow_route") or "",
        "fast_gate_decision": result.get("fast_gate_decision") or "",
        "llm_adjudication_used": bool(result.get("llm_adjudication_used")),
        "external_retrieval_used": bool(result.get("external_retrieval_used")),
    }


def _display_curation_decision(result: dict) -> str:
    if _display_final_call_type(result) != "full_ec":
        return "REVIEW"
    return str(result.get("curation_decision") or "REVIEW").upper()


def _display_biological_status(result: dict) -> str:
    if _display_final_call_type(result) != "full_ec":
        return "candidate_proposed"
    return str(result.get("biological_call_status") or "candidate_proposed")


def _annotation_output_class(result: dict) -> str:
    if result.get("curation_decision") == "REJECT":
        return "rejected_candidate"
    display_type = _display_final_call_type(result)
    if display_type in {"full_ec", "low_confidence_full_ec_candidate"}:
        return "sealed_ec" if _display_curation_decision(result) == "SEAL" else "candidate_ec"
    if display_type == "low_confidence_function_name":
        return "family_level_function"
    return "no_reliable_enzyme_call"


def _annotation_output_label(result: dict) -> str:
    return {
        "sealed_ec": "Sealed EC",
        "candidate_ec": "Candidate EC",
        "family_level_function": "Family-level function",
        "no_reliable_enzyme_call": "No reliable enzyme call",
        "rejected_candidate": "Rejected candidate",
    }.get(_annotation_output_class(result), _annotation_output_class(result).replace("_", " "))


def _display_final_call(result: dict) -> str:
    final_call = str(result.get("final_call") or "")
    if result.get("final_call_type") == "full_ec" and _looks_like_full_ec(final_call):
        return final_call
    candidates = _specific_ec_candidate_dicts(result)
    if candidates:
        label = candidates[0]["ec_id"]
        if candidates[0].get("name"):
            label = f"{label} ({candidates[0]['name']})"
        return label
    return "No specific EC candidate resolved"


def _display_final_call_type(result: dict) -> str:
    final_call = str(result.get("final_call") or "")
    if result.get("final_call_type") == "full_ec" and _looks_like_full_ec(final_call):
        return "full_ec"
    if _specific_ec_candidate_dicts(result):
        return "low_confidence_full_ec_candidate"
    return "no_specific_ec_candidate"


def _specific_ec_candidate_dicts(result: dict) -> list[dict]:
    candidates: list[dict] = []
    seen: set[str] = set()

    def add(ec_id: str, name: str = "", confidence: str = "low", caveat: str = "") -> None:
        ec_id = str(ec_id).strip()
        if not _looks_like_full_ec(ec_id) or ec_id in seen:
            return
        seen.add(ec_id)
        candidates.append(
            {
                "ec_id": ec_id,
                "name": str(name or ""),
                "confidence": str(confidence or "low"),
                "evidence_basis": [],
                "caveat": str(caveat or "Tentative candidate for follow-up; not a sealed annotation."),
            }
        )

    for item in result.get("specific_ec_candidates", []) or []:
        if isinstance(item, dict):
            add(item.get("ec_id", ""), item.get("name", ""), item.get("confidence", "low"), item.get("caveat", ""))
    for candidate in result.get("candidate_calls", []) or []:
        add(str(candidate), confidence="medium" if str(candidate) == str(result.get("final_call") or "") else "low")
    for item in result.get("reaction_evidence", []) or []:
        add(str(item.get("ec_id") or ""), str(item.get("ec_name") or ""), "medium")
    for item in result.get("followup_evidence", []) or []:
        add(str(item.get("candidate_call") or ""))
        for ec_id in item.get("ec_terms", []) or []:
            add(str(ec_id))
    if not candidates:
        for ec_id, name in _fallback_specific_ec_candidates(result):
            add(ec_id, name, "low", "Hypothesis-only class fallback for prioritizing follow-up; not an annotation.")
    return candidates[:3]


def _fallback_specific_ec_candidates(result: dict) -> list[tuple[str, str]]:
    fallback = {
        "1": [("1.1.1.1", "alcohol dehydrogenase"), ("1.1.1.37", "malate dehydrogenase"), ("1.2.1.12", "glyceraldehyde-3-phosphate dehydrogenase")],
        "2": [("2.7.1.1", "hexokinase"), ("2.7.7.7", "DNA-directed DNA polymerase"), ("2.1.1.37", "DNA methyltransferase")],
        "3": [("3.1.1.1", "carboxylesterase"), ("3.1.2.12", "S-formylglutathione hydrolase"), ("3.1.3.2", "acid phosphatase")],
        "4": [("4.1.1.1", "pyruvate decarboxylase"), ("4.2.1.1", "carbonic anhydrase"), ("4.3.1.3", "histidine ammonia-lyase")],
        "5": [("5.3.1.9", "glucose-6-phosphate isomerase"), ("5.4.2.2", "phosphoglucomutase"), ("5.1.3.2", "UDP-glucose 4-epimerase")],
        "6": [("6.3.1.14", "diphthine-ammonia ligase"), ("6.3.2.2", "glutamate-cysteine ligase"), ("6.3.4.13", "phosphoribosylamine-glycine ligase")],
        "7": [("7.1.2.2", "NADH:ubiquinone reductase"), ("7.2.2.8", "P-type Na+ transporter"), ("7.4.2.8", "ABC-type phosphate transporter")],
    }
    for call in result.get("candidate_calls", []) or [result.get("final_call", "")]:
        parts = str(call).split(".")
        if len(parts) != 4 or not parts[0].isdigit() or "-" not in parts:
            continue
        class_candidates = fallback.get(parts[0], [])
        if parts[1].isdigit():
            prefix = f"{parts[0]}.{parts[1]}."
            narrowed = [item for item in class_candidates if item[0].startswith(prefix)]
            if narrowed:
                return narrowed[:3]
        return class_candidates[:3]
    return []


def _full_ec_result(result: dict) -> str:
    final_call = str(result.get("final_call") or "")
    if result.get("final_call_type") == "full_ec" and _looks_like_full_ec(final_call):
        return final_call
    return "No full EC candidate"


def _full_ec_result_type(result: dict) -> str:
    final_call = str(result.get("final_call") or "")
    if result.get("final_call_type") == "full_ec" and _looks_like_full_ec(final_call):
        return "full_ec"
    return "no_full_ec_candidate"


def _display_summary(result: dict) -> str:
    if _display_final_call_type(result) == "full_ec":
        return str(result.get("final_decision_summary") or result.get("overall_rationale") or "")
    display_call = _display_final_call(result)
    if _display_final_call_type(result) == "low_confidence_full_ec_candidate":
        return (
            f"Low-confidence specific EC candidate: {display_call} "
            f"(shortlist proposal; REVIEW, {result.get('confidence', 'low')} confidence)."
        )
    return (
        f"No specific EC candidate resolved (REVIEW, "
        f"{result.get('confidence', 'low')} confidence)."
    )


def _display_decision_path(result: dict) -> list[str]:
    final_call = str(result.get("final_call") or "")
    display_call = _display_final_call(result)
    values = [str(item) for item in result.get("decision_path") or [] if str(item).strip()]
    original_decision = str(result.get("curation_decision") or "")
    display_decision = _display_curation_decision(result)
    displayed = []
    for item in values:
        if final_call and final_call != display_call:
            item = item.replace(final_call, display_call)
        if original_decision and display_decision and original_decision != display_decision:
            item = re.sub(
                r"Final curation decision:\s*[A-Z]+",
                f"Final curation decision: {display_decision}",
                item,
            )
            item = item.replace(
                f"curation decision is {original_decision}",
                f"curation decision is {display_decision}",
            )
        displayed.append(item)
    return displayed


def _looks_like_full_ec(value: str) -> bool:
    parts = value.split(".")
    return len(parts) == 4 and all(part.isdigit() for part in parts)


_EC_CLASS_LABELS = {
    "1": "oxidoreductase activity",
    "2": "transferase activity",
    "3": "hydrolase activity",
    "4": "lyase activity",
    "5": "isomerase activity",
    "6": "ligase activity",
    "7": "translocase activity",
}


_FUNCTION_KEYWORDS = [
    "diphthine-ammonia ligase activity",
    "junction-resolving enzyme activity",
    "oxidoreductase activity",
    "dehydrogenase activity",
    "monooxygenase activity",
    "dioxygenase activity",
    "reductase activity",
    "hydrolase activity",
    "peptidase activity",
    "protease activity",
    "phosphatase activity",
    "nuclease activity",
    "endonuclease activity",
    "exonuclease activity",
    "transferase activity",
    "methyltransferase activity",
    "glycosyltransferase activity",
    "kinase activity",
    "ligase activity",
    "synthetase activity",
    "lyase activity",
    "decarboxylase activity",
    "isomerase activity",
    "transporter activity",
    "translocase activity",
    "ATPase activity",
    "resolvase",
    "structural molecule activity",
    "DNA binding",
    "RNA binding",
]


_GENERIC_FUNCTION_LABELS = {
    "catalytic activity",
    "binding",
    "protein binding",
    "molecular function",
    "metabolic process",
    "membrane",
    "cytoplasm",
    "cytosol",
    "host cell",
    "integral component of membrane",
    "plasma membrane",
    "protein-containing complex",
}


_FUNCTION_LABEL_MARKERS = (
    "activity",
    "enzyme",
    "oxidoreductase",
    "hydrolase",
    "transferase",
    "ligase",
    "lyase",
    "isomerase",
    "translocase",
    "nuclease",
    "peptidase",
    "protease",
    "kinase",
    "phosphatase",
    "reductase",
    "dehydrogenase",
    "synthetase",
    "synthase",
    "resolvase",
    "transporter",
    "binding",
    "structural molecule",
)


def _best_function_name_candidate(result: dict) -> str:
    scored: dict[str, float] = {}

    def add(label: str, score: float) -> None:
        clean_label = _clean_function_label(label)
        if not clean_label:
            return
        scored[clean_label] = max(scored.get(clean_label, 0), score + _label_quality_bonus(clean_label))

    final_call = str(result.get("final_call") or "")
    ec_label = _partial_ec_label(final_call)
    if ec_label:
        add(ec_label, 35)

    for candidate in result.get("candidate_calls", []) or []:
        ec_label = _partial_ec_label(str(candidate))
        if ec_label:
            add(ec_label, 25)

    for verdict in result.get("tool_verdicts", []) or []:
        base = {
            "supportive": 60,
            "generic": 38,
            "insufficient": 15,
            "conflicting": 5,
        }.get(verdict.get("tool_verdict"), 10)
        add(_partial_ec_label(str(verdict.get("tool_top_call") or "")), base)
        for field in (
            "tool_top_call",
            "tool_analysis_summary",
            "tool_rationale",
            "tool_reasoning",
        ):
            for label in _extract_function_labels(str(verdict.get(field) or "")):
                add(label, base)

    for field, base in (
        ("decisive_evidence", 55),
        ("final_decision_reason", 48),
        ("overall_rationale", 42),
        ("abstract_support_summary", 28),
        ("document_support_summary", 28),
        ("evidence_gaps", 12),
    ):
        value = result.get(field) or []
        values = value if isinstance(value, list) else [value]
        for item in values:
            for label in _extract_function_labels(str(item)):
                add(label, base)

    if not scored:
        return ""
    return max(scored.items(), key=lambda item: (item[1], len(item[0])))[0]


def _partial_ec_label(value: str) -> str:
    parts = value.strip().split(".")
    if len(parts) != 4 or not parts[0].isdigit() or "-" not in parts:
        return ""
    return _EC_CLASS_LABELS.get(parts[0], "")


def _extract_function_labels(text: str) -> list[str]:
    if not text:
        return []
    labels: list[str] = []
    labels.extend(re.findall(r"GO:\d+\s*\(([^)]+)\)", text))
    lower_text = text.lower()
    for keyword in _FUNCTION_KEYWORDS:
        if keyword.lower() in lower_text:
            labels.append(keyword)
    for enzyme_class, label in (
        ("oxidoreductase", "oxidoreductase activity"),
        ("hydrolase", "hydrolase activity"),
        ("transferase", "transferase activity"),
        ("ligase", "ligase activity"),
        ("lyase", "lyase activity"),
        ("isomerase", "isomerase activity"),
        ("translocase", "translocase activity"),
    ):
        if enzyme_class in lower_text:
            labels.append(label)
    return labels


def _clean_function_label(label: str) -> str:
    label = re.sub(r"\s+", " ", label.strip(" .;,:"))
    if not label:
        return ""
    lower_label = label.lower()
    if lower_label in _GENERIC_FUNCTION_LABELS:
        return ""
    if "obsolete" in lower_label:
        return ""
    if not any(marker in lower_label for marker in _FUNCTION_LABEL_MARKERS):
        return ""
    if re.fullmatch(r"\d+(?:\.[\d-]+){0,3}", label):
        return ""
    if lower_label.startswith("no "):
        return ""
    return lower_label


def _label_quality_bonus(label: str) -> float:
    bonus = 0.0
    if label.endswith("activity"):
        bonus += 12
    if any(term in label for term in ("oxidoreductase", "hydrolase", "transferase", "ligase", "lyase", "isomerase", "endonuclease")):
        bonus += 10
    if "binding" in label:
        bonus -= 12
    if "structural molecule" in label:
        bonus -= 8
    return bonus


def _overview_row(result: dict) -> str:
    protein_id = _h(result.get("protein_id"))
    decision = _display_curation_decision(result)
    return (
        "<tr>"
        f"<td><a href=\"#{_anchor(protein_id)}\">{protein_id}</a></td>"
        f"<td>{_decision_chip(decision)}</td>"
        f"<td>{_status_label(_display_biological_status(result))}<br><span class=\"muted\">{_h(result.get('evidence_tier') or 'insufficient')}</span></td>"
        f"<td>{_h(_annotation_output_label(result))}</td>"
        f"<td><strong>{_h(_display_final_call(result))}</strong><br><span class=\"muted\">{_h(_display_final_call_type(result))}</span>{_candidate_shortlist_line(result)}</td>"
        f"<td>{_h(_followup_label(result))}<br><span class=\"muted\">rerun: {_h(_rerun_evidence_label(result))}</span></td>"
        f"<td>{_h(result.get('confidence'))}</td>"
        f"<td>{_h(_display_summary(result))}</td>"
        "</tr>"
    )


def _candidate_shortlist_line(result: dict) -> str:
    candidates = _specific_ec_candidate_dicts(result)
    if not candidates:
        return ""
    values = ", ".join(item["ec_id"] for item in candidates[:3])
    return f"<br><span class=\"muted\">Candidate ECs: {_h(values)}</span>"


def _protein_section(result: dict) -> str:
    protein_id = _h(result.get("protein_id"))
    decision = _display_curation_decision(result)
    return f"""
<article class="protein-card" id="{_anchor(protein_id)}">
  <div class="protein-head">
    <div>
      <h2>{protein_id}</h2>
      <p class="muted">{_h(_display_summary(result))}</p>
    </div>
    <div>{_decision_chip(decision)}</div>
  </div>
  <div class="summary-strip">
    <div><span class="label">Primary EC result</span><strong>{_h(_display_final_call(result))}</strong></div>
    <div><span class="label">Biological status</span><strong>{_status_label(_display_biological_status(result))}</strong></div>
    <div><span class="label">Output class</span><strong>{_h(_annotation_output_label(result))}</strong></div>
    <div><span class="label">Evidence tier</span><strong>{_h(result.get("evidence_tier") or "insufficient")}</strong></div>
    <div><span class="label">Reaction check</span><strong>{_h(result.get("reaction_check_status") or "not_evaluated")}</strong></div>
  </div>
  {_input_metadata_section(result)}
  <div class="panel">
    <h3>Decision Diagram</h3>
    {_decision_tree(result)}
    <p><strong>Seal provenance:</strong> {_h(result.get("seal_reason_summary") or "Not sealed; remaining evidence gates require review.")}</p>
    {_provenance_chips(result)}
    <h3>Step-by-step Route</h3>
    {_list(_display_decision_path(result))}
  </div>
  <div class="panel">
    <h3>Follow-up Verification Loop</h3>
    {_followup_section(result)}
  </div>
  <div class="panel">
    <h3>Reaction-level Evidence</h3>
    {_reaction_evidence_section(result)}
  </div>
  <div class="panel">
    <h3>Specific EC Candidate Shortlist</h3>
    {_specific_ec_candidate_section(result)}
  </div>
  <div class="panel">
    <h3>Domain / Motif Evidence</h3>
    {_domain_evidence_section(result)}
  </div>
  <div class="evidence-grid">
    {_mini_card("Supports", result.get("decisive_evidence"), "No decisive support recorded.")}
    {_mini_card("Limits", result.get("evidence_gaps"), "No major evidence gaps recorded.")}
    {_mini_card("Conflicts", result.get("conflicting_evidence"), "No material conflicts recorded.")}
    {_mini_card("Recommended Next Actions", result.get("recommended_next_actions"), "No follow-up actions recorded.")}
  </div>
  <div class="check-grid">
    {_mini_card("Passed Checks", result.get("passed_checks"), "No checks passed strongly enough to record.")}
    {_mini_card("Failed Checks", result.get("failed_checks"), "No failed checks recorded.")}
    {_mini_card("Not Evaluated", result.get("not_evaluated_checks"), "All planned checks were evaluated.")}
  </div>
  <div class="panel">
    <h3>Per-tool Analysis</h3>
    {_tool_table(result.get("tool_verdicts") or [])}
  </div>
  <div class="panel">
    <h3>External Knowledge Evidence</h3>
    {_external_sources(result)}
  </div>
</article>
"""


def _input_metadata_section(result: dict) -> str:
    metadata = result.get("input_metadata") or {}
    if not isinstance(metadata, dict) or not metadata:
        return ""
    items = []
    for label, key in (
        ("Essentiality label", "essentiality_call"),
        ("Name", "input_name"),
        ("Original description", "input_description"),
    ):
        value = metadata.get(key)
        if value:
            items.append(
                f"<div><span class=\"label\">{_h(label)}</span><strong>{_h(value)}</strong></div>"
            )
    if not items:
        return ""
    return f"""
  <div class="panel compact-panel">
    <h3>Input Metadata</h3>
    <div class="summary-strip">{''.join(items)}</div>
  </div>
"""


def _specific_ec_candidate_section(result: dict) -> str:
    candidates = _specific_ec_candidate_dicts(result)
    if not candidates:
        return "<p class=\"muted\">No specific EC candidate could be proposed from the selected evidence.</p>"
    cards: list[str] = []
    for item in candidates:
        basis = "; ".join(str(value) for value in item.get("evidence_basis") or [])
        title = item["ec_id"] + (f" · {item['name']}" if item.get("name") else "")
        cards.append(
            "<div class=\"source\">"
            f"<strong>{_h(title)}</strong>"
            f"<p><strong>Confidence:</strong> {_h(item.get('confidence') or 'low')}</p>"
            f"<p class=\"muted\"><strong>Basis:</strong> {_h(basis or 'Candidate proposed from available evidence.')}</p>"
            f"<p class=\"muted\"><strong>Caveat:</strong> {_h(item.get('caveat') or 'Tentative candidate for follow-up; not a sealed annotation.')}</p>"
            "</div>"
        )
    return "".join(cards)


def _specific_ec_candidates_tsv(result: dict) -> str:
    values = []
    for item in _specific_ec_candidate_dicts(result):
        label = item["ec_id"]
        if item.get("name"):
            label = f"{label} ({item['name']})"
        values.append(f"{label} [{item.get('confidence', 'low')}]")
    return " | ".join(values)


def _reaction_evidence_section(result: dict) -> str:
    evidence = result.get("reaction_evidence") or []
    if not evidence:
        return "<p class=\"muted\">No EC/Rhea reaction equation, substrate/cofactor context, or active-site motif evidence was recorded.</p>"
    cards: list[str] = []
    for item in evidence[:3]:
        equation = (item.get("reaction_equations") or [""])[0]
        rhea = ", ".join(str(value) for value in item.get("rhea_ids") or [])
        substrates = ", ".join(str(value) for value in item.get("substrates") or [])
        cofactors = ", ".join(str(value) for value in item.get("cofactors") or [])
        motifs = ", ".join(str(value) for value in item.get("active_site_motifs") or [])
        cards.append(
            "<div class=\"source\">"
            f"<strong>{_h(item.get('ec_id') or '')} {_h(item.get('ec_name') or '')}</strong>"
            f"<p>{_h(equation or item.get('evidence_summary') or 'Reaction equation not available.')}</p>"
            f"<p class=\"muted\"><strong>Rhea:</strong> {_h(rhea or 'not mapped')}</p>"
            f"<p class=\"muted\"><strong>Substrate context:</strong> {_h(substrates or 'not extracted')}</p>"
            f"<p class=\"muted\"><strong>Cofactor context:</strong> {_h(cofactors or 'not extracted')}</p>"
            f"<p class=\"muted\"><strong>Active-site / motif hints:</strong> {_h(motifs or 'not evaluated')}</p>"
            "</div>"
        )
    return "".join(cards)


def _domain_evidence_section(result: dict) -> str:
    evidence = result.get("domain_evidence") or []
    if not evidence:
        return "<p class=\"muted\">No Pfam/InterPro/PROSITE motif or active-site conservation evidence was recorded.</p>"
    cards: list[str] = []
    for item in evidence[:4]:
        motifs = ", ".join(str(value) for value in item.get("active_site_motifs") or [])
        residues = ", ".join(str(value) for value in item.get("catalytic_residue_hints") or [])
        cards.append(
            "<div class=\"source\">"
            f"<strong>{_h(item.get('domain_id') or item.get('domain_name') or item.get('evidence_type'))}</strong>"
            f"<p>{_h(item.get('evidence_summary') or 'Domain/motif evidence captured.')}</p>"
            f"<p class=\"muted\"><strong>Source:</strong> {_h(item.get('source') or 'selected outputs')}</p>"
            f"<p class=\"muted\"><strong>Evidence type:</strong> {_h(item.get('evidence_type') or 'context')}</p>"
            f"<p class=\"muted\"><strong>Active-site motifs:</strong> {_h(motifs or 'not captured')}</p>"
            f"<p class=\"muted\"><strong>Catalytic residues:</strong> {_h(residues or 'not captured')}</p>"
            "</div>"
        )
    return "".join(cards)


def _provenance_chips(result: dict) -> str:
    values = [str(item) for item in result.get("evidence_provenance") or [] if str(item).strip()]
    if not values:
        return "<p class=\"muted\">No compact evidence provenance labels were recorded.</p>"
    return "<p>" + " ".join(f"<span class=\"chip\">{_h(value)}</span>" for value in values[:8]) + "</p>"


def _decision_tree(result: dict) -> str:
    return f"""
<div class="decision-tree">
  <div class="tree-node"><span>1. Tool evidence</span><strong>{_h(_display_final_call(result))}</strong><small>{_h(_display_final_call_type(result))}</small></div>
  <div class="tree-node"><span>2. Homology / structure</span><strong>{_h(result.get("evidence_tier") or "insufficient")}</strong><small>{_h(result.get("curation_route") or "weak_or_no_match")}</small></div>
  <div class="tree-node"><span>3. Reaction gate</span><strong>{_h(result.get("reaction_check_status") or "not_evaluated")}</strong><small>{_h(result.get("reaction_check_reason") or "Not evaluated.")}</small></div>
  <div class="tree-node"><span>4. External knowledge</span><strong>{_h(result.get("literature_support_level") or "none")}</strong><small>{len(result.get("document_evidence") or [])} document item(s)</small></div>
  <div class="tree-node"><span>5. Outcome</span><strong>{_h(_display_curation_decision(result))}</strong><small>{_status_label(_display_biological_status(result))}</small></div>
</div>
"""


def _followup_label(result: dict) -> str:
    if not result.get("followup_triggered"):
        return "not triggered"
    return str(result.get("followup_decision_change") or "no_change")


def _rerun_evidence_label(result: dict) -> str:
    tools: list[str] = []
    unavailable: list[str] = []
    rerun_action_types = {
        "blast_rerun",
        "trembl_blast_rerun",
        "diamond_rerun",
        "kofamscan_scan",
        "foldseek_rerun",
        "folddisco_rerun",
    }
    for action in result.get("followup_actions") or []:
        action_type = str(action.get("action_type") or "")
        if action_type not in rerun_action_types:
            continue
        tool = (
            action_type.replace("_rerun", "")
            .replace("_scan", "")
            .replace("trembl_blast", "trembl")
        )
        if action.get("evidence_added"):
            tools.append(tool)
        elif action.get("status") == "unavailable":
            unavailable.append(tool)
    if tools:
        return "+".join(dict.fromkeys(tools))
    if unavailable:
        return "unavailable: " + "+".join(dict.fromkeys(unavailable))
    return "none"


def _followup_section(result: dict) -> str:
    initial_decision = result.get("initial_curation_decision") or result.get("curation_decision")
    initial_call = result.get("initial_final_call") or result.get("final_call")
    actions = result.get("followup_actions") or []
    evidence = result.get("followup_evidence") or []
    action_cards = "".join(_followup_action_card(action) for action in actions)
    evidence_list = _list(
        [
            f"{item.get('source')}: {item.get('summary')}"
            for item in evidence
            if item.get("summary")
        ],
        empty="No follow-up evidence was added.",
        limit=8,
    )
    added_evidence = _list(
        result.get("followup_added_evidence_summary") or [],
        empty="No new follow-up evidence was added.",
        limit=6,
    )
    candidate_evidence = _list(
        result.get("followup_candidate_evidence_summary")
        or _followup_candidate_evidence_summary(result),
        empty="No candidate-level evidence was added by follow-up.",
        limit=6,
    )
    seal_grade_evidence = _list(
        result.get("followup_seal_grade_evidence_summary")
        or _followup_seal_grade_evidence_summary(result),
        empty="No follow-up evidence crossed the stricter seal-grade gates.",
        limit=6,
    )
    no_improvement_reasons = _list(
        result.get("followup_no_improvement_reasons")
        or _followup_no_improvement_reasons(result),
        empty="Follow-up changed the decision or no blocking reason was recorded.",
        limit=6,
    )
    remaining_gates = _list(
        result.get("followup_remaining_gates") or _followup_remaining_gates(result),
        empty="No remaining follow-up gate was recorded.",
        limit=6,
    )
    round_timeline = _list(
        result.get("followup_round_summaries") or [
            result.get("followup_round1_summary"),
            result.get("followup_round2_summary"),
        ],
        empty="No round timeline was recorded.",
        limit=4,
    )
    return f"""
<div class="followup-flow">
  <div class="tree-node"><span>Round 1</span><strong>{_h(initial_decision)}</strong><small>{_h(initial_call)} · {_h(result.get("initial_confidence") or result.get("confidence"))}</small></div>
  <div class="tree-node"><span>Local follow-up</span><strong>{'Triggered' if result.get("followup_triggered") else 'Not triggered'}</strong><small>{len(actions)} action(s), {len(evidence)} evidence item(s)</small></div>
  <div class="tree-node"><span>Final round</span><strong>{_h(_display_curation_decision(result))}</strong><small>{_h(_display_final_call(result))} · {_h(result.get("confidence"))}</small></div>
</div>
<h4>Round timeline</h4>
{round_timeline}
<div class="followup-flow">
  <div class="tree-node"><span>Before</span><strong>{_h(result.get("followup_round1_summary") or initial_decision)}</strong></div>
  <div class="tree-node"><span>Evidence added</span><small>{added_evidence}</small></div>
  <div class="tree-node"><span>After</span><strong>{_h(result.get("followup_round2_summary") or _display_curation_decision(result))}</strong></div>
</div>
<p><strong>Loop summary:</strong> {_h(result.get("followup_summary") or "No follow-up summary recorded.")}</p>
<p><strong>Decision change:</strong> {_h(result.get("followup_decision_change") or "not_triggered")}</p>
<p><strong>Local rerun runtime:</strong> {_h(result.get("followup_rerun_runtime_seconds") or 0)}s</p>
<div class="evidence-grid">
  <div class="mini-card"><h3>Candidate-level evidence</h3>{candidate_evidence}</div>
  <div class="mini-card"><h3>Seal-grade evidence</h3>{seal_grade_evidence}</div>
  <div class="mini-card"><h3>Why not improved</h3>{no_improvement_reasons}</div>
  <div class="mini-card"><h3>Remaining gates</h3>{remaining_gates}</div>
</div>
{action_cards or '<p class="muted">No follow-up actions were attempted.</p>'}
<h3>Evidence added or captured</h3>
{evidence_list}
"""


def _followup_candidate_evidence_summary(result: dict) -> list[str]:
    values: list[str] = []
    for action in result.get("followup_actions") or []:
        if action.get("evidence_added"):
            summary = action.get("top_hit_summary") or action.get("summary")
            if summary:
                values.append(f"{str(action.get('action_type') or '').replace('_', ' ')}: {summary}")
    for item in result.get("followup_evidence") or []:
        if item.get("evidence_added") and item.get("summary"):
            source = item.get("source") or "follow-up evidence"
            values.append(f"{source}: {item.get('summary')}")
    return list(dict.fromkeys(str(value) for value in values if value))[:8]


def _followup_seal_grade_evidence_summary(result: dict) -> list[str]:
    values: list[str] = []
    for item in result.get("followup_evidence") or []:
        if not item.get("evidence_added"):
            continue
        evidence_type = str(item.get("evidence_type") or "").lower()
        metrics = item.get("metrics") or {}
        if "homology" in evidence_type and _strong_sequence_metrics(metrics):
            values.append(f"Strong sequence evidence: {item.get('summary')}")
        elif "structure" in evidence_type and _strong_structure_metrics(metrics):
            values.append(f"Strong structure evidence: {item.get('summary')}")
        elif evidence_type in {"active_site_conservation", "active_site_motif"}:
            values.append(f"Active-site evidence: {item.get('summary')}")
    for action in result.get("followup_actions") or []:
        if (
            action.get("evidence_added")
            and action.get("action_type") == "active_site_conservation_check"
            and action.get("summary")
        ):
            values.append(f"Active-site evidence: {action.get('summary')}")
    return list(dict.fromkeys(str(value) for value in values if value))[:6]


def _followup_remaining_gates(result: dict) -> list[str]:
    gates: list[str] = []
    text = " ".join(
        str(item)
        for item in [
            result.get("reaction_check_reason"),
            *(result.get("evidence_gaps") or []),
            *(result.get("failed_checks") or []),
            *(result.get("not_evaluated_checks") or []),
            *(result.get("recommended_next_actions") or []),
        ]
        if item
    ).lower()
    if any(term in text for term in ("homology", "blast", "swiss-prot", "sequence")):
        gates.append("curated sequence-homology support")
    if any(term in text for term in ("structure", "foldseek", "pdb", "structural")):
        gates.append("structure similarity support")
    if any(term in text for term in ("reaction", "rhea", "substrate", "cofactor")):
        gates.append("reaction/substrate/cofactor support")
    if any(term in text for term in ("domain", "motif", "active-site", "active site", "catalytic residue")):
        gates.append("domain/motif/active-site support")
    for action in result.get("followup_actions") or []:
        if action.get("status") == "unavailable":
            next_tool = str(action.get("next_tool_if_unresolved") or "").lower()
            if any(term in next_tool for term in ("trembl", "uniparc", "mgnify")):
                gates.append("broader sequence database search")
            if any(term in next_tool for term in ("pfam", "interproscan", "prosite", "smart")):
                gates.append("domain/motif scan")
            if any(term in next_tool for term in ("active-site", "active site", "substrate")):
                gates.append("active-site/substrate validation")
    return list(dict.fromkeys(gates))[:6]


def _followup_no_improvement_reasons(result: dict) -> list[str]:
    if not result.get("followup_triggered"):
        return ["Follow-up was not triggered because the first-pass decision did not require it."]
    if result.get("followup_decision_change") not in {"", None, "no_change", "no_new_evidence"}:
        return []
    actions = result.get("followup_actions") or []
    evidence = result.get("followup_evidence") or []
    reasons: list[str] = []
    if not any(str(action.get("action_type") or "").endswith("_rerun") for action in actions):
        reasons.append("No executable local rerun was attempted; only existing outputs or local lookup tables were inspected.")
    unavailable = [
        str(action.get("action_type") or "").replace("_", " ")
        for action in actions
        if action.get("status") == "unavailable"
    ]
    if unavailable:
        reasons.append("Missing local capability: " + ", ".join(list(dict.fromkeys(unavailable))[:5]) + ".")
    no_hit_actions = [
        str(action.get("action_type") or "").replace("_", " ")
        for action in actions
        if action.get("status") == "skipped"
        and not action.get("evidence_added")
        and any(
            phrase in str(action.get("summary") or "").lower()
            for phrase in ("no hits", "no ec/go", "no relaxed", "no full ec", "no ec-bearing")
        )
    ]
    if no_hit_actions:
        reasons.append(
            "Follow-up found no usable EC/GO/Rhea-linked evidence from: "
            + ", ".join(list(dict.fromkeys(no_hit_actions))[:5])
            + "."
        )
    if evidence and not _followup_seal_grade_evidence_summary(result):
        reasons.append("New evidence was candidate-level only; it did not satisfy seal-grade homology/structure/active-site gates.")
    if result.get("curation_decision") == "REVIEW":
        gates = _followup_remaining_gates(result)
        if gates:
            reasons.append("Remaining gate(s): " + "; ".join(gates[:3]))
    if not reasons:
        reasons.append("Follow-up did not materially change the evidence tier or final curation decision.")
    return list(dict.fromkeys(reason for reason in reasons if reason))[:6]


def _strong_sequence_metrics(metrics: dict) -> bool:
    evalue = _maybe_float(metrics.get("evalue"))
    bitscore = _maybe_float(metrics.get("bitscore"))
    return (
        _to_float(metrics.get("pident")) >= 60
        and _to_float(metrics.get("qcovs")) >= 80
        and ((evalue is not None and evalue <= 1e-5) or (bitscore is not None and bitscore >= 150))
    )


def _strong_structure_metrics(metrics: dict) -> bool:
    return (
        _to_float(metrics.get("bits")) >= 150
        and _to_float(metrics.get("qtmscore")) >= 0.8
        and _to_float(metrics.get("ttmscore")) >= 0.8
    )


def _to_float(value: object) -> float:
    try:
        return float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return 0.0


def _maybe_float(value: object) -> float | None:
    try:
        return float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def _followup_action_card(action: dict) -> str:
    status = _h(action.get("status") or "skipped")
    round_label = f"Round {action.get('round_number')}" if action.get("round_number") else "Round unknown"
    command = action.get("command_summary") or ""
    new_hits = action.get("new_hits_count") or 0
    top_hit = action.get("top_hit_summary") or ""
    runtime = action.get("runtime_seconds")
    outputs = action.get("output_files") or []
    profile = action.get("rerun_profile") or ""
    profile_reason = action.get("rerun_profile_reason") or ""
    parameters = action.get("rerun_parameters") or {}
    feedback = action.get("llm_feedback_used") or []
    output_list = _list(outputs, empty="No output files recorded.", limit=6) if outputs else ""
    extras = []
    if profile:
        extras.append(f"<p class=\"muted\"><strong>LLM-guided profile:</strong> {_h(profile)}</p>")
    if profile_reason:
        extras.append(f"<p class=\"muted\"><strong>Profile reason:</strong> {_h(profile_reason)}</p>")
    if feedback:
        extras.append(f"<p class=\"muted\"><strong>Verifier feedback used:</strong> {_h(' | '.join(str(item) for item in feedback[:4]))}</p>")
    if parameters:
        extras.append(f"<p class=\"muted\"><strong>Parameters/details:</strong> <code>{_h(json.dumps(parameters, sort_keys=True))}</code></p>")
    if command:
        extras.append(f"<p class=\"muted\"><strong>Command:</strong> <code>{_h(command)}</code></p>")
    if new_hits:
        extras.append(f"<p class=\"muted\"><strong>New hits:</strong> {_h(new_hits)}</p>")
    if top_hit:
        extras.append(f"<p class=\"muted\"><strong>Top hit:</strong> {_h(top_hit)}</p>")
    if runtime:
        extras.append(f"<p class=\"muted\"><strong>Runtime:</strong> {_h(runtime)}s</p>")
    if output_list:
        extras.append(output_list)
    return (
        f"<div class=\"followup-card {status}\">"
        f"<strong>{_h(str(action.get('action_type') or '').replace('_', ' '))}</strong>"
        f"<br><small>{_h(round_label)} · {status}</small>"
        f"<p>{_h(action.get('summary') or '')}</p>"
        f"{''.join(extras)}"
        f"<p class=\"muted\">{_h(action.get('next_tool_if_unresolved') or '')}</p>"
        "</div>"
    )


def _mini_card(title: str, items: Any, empty: str) -> str:
    return f"<div class=\"mini-card\"><h3>{_h(title)}</h3>{_list(items, empty=empty, limit=8)}</div>"


def _list(items: Any, *, empty: str = "Not available.", limit: int | None = None) -> str:
    values = [str(item) for item in (items or []) if str(item).strip()]
    if limit is not None:
        values = values[:limit]
    if not values:
        return f"<p class=\"muted\">{_h(empty)}</p>"
    return "<ul>" + "".join(f"<li>{_h(item)}</li>" for item in values) + "</ul>"


def _tool_table(tool_verdicts: list[dict]) -> str:
    if not tool_verdicts:
        return "<p class=\"muted\">No tool-level analysis was recorded.</p>"
    rows = []
    for item in tool_verdicts:
        rows.append(
            "<tr>"
            f"<td><strong>{_h(item.get('tool'))}</strong></td>"
            f"<td>{_h(item.get('tool_top_call'))}</td>"
            f"<td>{_h(item.get('tool_verdict'))}</td>"
            f"<td>{_h(item.get('tool_supports_final_call'))}</td>"
            f"<td>{_h(item.get('tool_analysis_summary') or item.get('tool_rationale'))}</td>"
            "</tr>"
        )
    return (
        "<table><thead><tr><th>Tool</th><th>Top call</th><th>Verdict</th><th>Supports final?</th><th>Interpretation</th></tr></thead>"
        f"<tbody>{''.join(rows)}</tbody></table>"
    )


def _external_sources(result: dict) -> str:
    cards = []
    cards.append(
        "<div class=\"external-summary\">"
        "<span>Abstract conclusion</span>"
        f"<p>{_h(result.get('abstract_support_summary') or result.get('literature_reason') or 'No abstract-backed conclusion was available.')}</p>"
        "</div>"
    )
    cards.append(
        "<div class=\"external-summary\">"
        "<span>Document conclusion</span>"
        f"<p>{_h(result.get('document_support_summary') or 'No document-level conclusion was available.')}</p>"
        "</div>"
    )
    for item, group in _top_external_items(result, limit=4):
        text = item.get("abstract_text") or item.get("abstract_excerpt")
        if group == "document":
            text = item.get("function_claim") or item.get("conclusion_excerpt")
        cards.append(
            _source_card(
                title=item.get("title"),
                badge=(
                    f"{item.get('source', 'literature')} / {item.get('evidence_type', 'abstract')}"
                    if group == "literature"
                    else f"{item.get('source', 'document')} / {item.get('support_level', 'insufficient')}"
                ),
                conclusion=_source_conclusion(text, result)
                or (
                    "Abstract retrieved, but no function-specific conclusion was extracted."
                    if group == "literature"
                    else "Document retrieved, but no function-specific conclusion was extracted."
                ),
                text=_compact_text(text or ""),
                url=item.get("url"),
                query=item.get("query_used"),
            )
        )
    if len(cards) == 2 and not (result.get("literature_evidence") or result.get("document_evidence")):
        return "<p class=\"muted\">No external knowledge evidence was retrieved for this protein.</p>"
    return "".join(cards)


def _top_external_items(result: dict, *, limit: int) -> list[tuple[dict, str]]:
    items: list[tuple[dict, str]] = []
    for item in result.get("literature_evidence") or []:
        items.append((item, "literature"))
    for item in result.get("document_evidence") or []:
        items.append((item, "document"))
    return sorted(
        items,
        key=lambda pair: (
            _external_evidence_score(pair[0], result, pair[1]),
            1 if pair[1] == "literature" else 0,
        ),
        reverse=True,
    )[:limit]


def _external_evidence_score(item: dict, result: dict, group: str) -> float:
    score = 25.0 if group == "literature" else 0.0
    support_level = str(item.get("support_level") or "").lower()
    source = str(item.get("source") or "").lower()
    text = " ".join(
        str(value)
        for value in [
            item.get("title"),
            item.get("function_claim"),
            item.get("conclusion_excerpt"),
            item.get("abstract_excerpt"),
            item.get("abstract_text"),
        ]
        if value
    ).lower()
    if source in {"uniprot", "interpro", "pfam", "prosite"}:
        score += 22
    if support_level == "supports":
        score += 30
    elif support_level == "conflicts":
        score += 28
    elif support_level == "broad_context":
        score += 10
    elif support_level == "insufficient":
        score -= 8
    for term in _conclusion_terms(result):
        if term in text:
            score += 8
    return score


def _source_card(*, title: Any, badge: str, conclusion: Any, text: Any, url: Any, query: Any) -> str:
    safe_url = _h(url)
    link = f"<a href=\"{safe_url}\">Open source</a>" if safe_url else ""
    return (
        "<div class=\"source\">"
        f"<strong>{_h(title)}</strong><br><small>{_h(badge)}</small>"
        "<div class=\"source-conclusion\">"
        "<span>Relevant conclusion</span>"
        f"<p>{_h(conclusion or 'No conclusion extracted.')}</p>"
        "</div>"
        f"<p class=\"muted\">{_h(text or 'No excerpt captured.')}</p>"
        f"<p class=\"muted\">Query: {_h(query or 'n/a')}</p>"
        f"{link}"
        "</div>"
    )


def _source_conclusion(text: Any, result: dict) -> str:
    compact = _compact_text(str(text or ""), max_length=1200)
    if not compact:
        return ""
    terms = _conclusion_terms(result)
    sentences = _split_sentences(compact)
    for sentence in sentences:
        lower_sentence = sentence.lower()
        if any(term in lower_sentence for term in terms):
            return _compact_text(sentence, max_length=360)
    for sentence in sentences:
        lower_sentence = sentence.lower()
        if any(marker in lower_sentence for marker in _FUNCTION_LABEL_MARKERS):
            return _compact_text(sentence, max_length=360)
    return _compact_text(sentences[0] if sentences else compact, max_length=360)


def _conclusion_terms(result: dict) -> list[str]:
    source_text = " ".join(
        str(value)
        for value in [
            _display_final_call(result),
            result.get("final_decision_reason"),
            result.get("overall_rationale"),
            " ".join(result.get("decisive_evidence", []) or []),
        ]
        if value
    )
    terms: list[str] = []
    for label in _extract_function_labels(source_text):
        terms.extend(token for token in label.lower().split() if len(token) >= 5)
    display_call = _display_final_call(result)
    if display_call and not display_call.startswith("No "):
        terms.extend(token for token in display_call.lower().split() if len(token) >= 5)
    return sorted(set(terms))


def _split_sentences(text: str) -> list[str]:
    return [part.strip() for part in re.split(r"(?<=[.!?])\s+", text) if part.strip()]


def _compact_text(text: str, max_length: int = 520) -> str:
    compact = " ".join(text.split())
    if len(compact) <= max_length:
        return compact
    truncated = compact[: max_length - 3].rsplit(" ", 1)[0].strip()
    return f"{truncated}..."


def _decision_chip(decision: str) -> str:
    css_class = {
        "SEAL": "seal",
        "REVIEW": "review",
        "REJECT": "reject",
    }.get(decision, "review")
    return f"<span class=\"chip {css_class}\">{_h(decision)}</span>"


def _status_label(status: Any) -> str:
    labels = {
        "sealed": "Sealed annotation",
        "candidate_proposed": "Candidate proposed",
        "no_call": "No-call",
        "rejected": "Rejected candidate",
    }
    return _h(labels.get(str(status or ""), str(status or "unknown")))


def _anchor(value: str) -> str:
    return "".join(char if char.isalnum() else "-" for char in value).strip("-")


def _h(value: Any) -> str:
    return escape(str(value if value is not None else ""), quote=True)
