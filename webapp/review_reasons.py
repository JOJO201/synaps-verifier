from __future__ import annotations

from typing import Any, Mapping


REVIEW_REASON_LABELS = {
    "missing_homology": "missing homology",
    "missing_structure": "missing structure",
    "missing_reaction_evidence": "missing reaction evidence",
    "model_only": "model-only",
    "broad_family_only": "broad family only",
    "missing_domain_or_active_site": "missing domain / active-site",
    "external_evidence_weak": "external evidence weak",
    "tool_conflict": "tool conflict",
}


def classify_review_reasons(result: Mapping[str, Any]) -> list[str]:
    if str(result.get("curation_decision") or "").upper() != "REVIEW":
        return []

    text = _combined_text(result)
    categories: list[str] = []
    evidence_tier = str(result.get("evidence_tier") or "").lower()
    final_call_type = str(result.get("final_call_type") or "")
    display_type = str(result.get("display_final_call_type") or "")

    if evidence_tier == "model_only" or "model-only" in text or "ml/plm only" in text:
        categories.append("model_only")
    if evidence_tier == "broad_signal" or final_call_type in {"partial_ec", "enzyme_unspecified"}:
        categories.append("broad_family_only")
    if display_type in {
        "low_confidence_function_name",
        "no_specific_function_candidate",
        "no_specific_ec_candidate",
    }:
        categories.append("broad_family_only")
    if any(term in text for term in ("no qualifying swiss-prot", "missing blast", "homology", "sequence")):
        if not _has_supportive_tool(result, "blast"):
            categories.append("missing_homology")
    if any(term in text for term in ("foldseek", "structure", "structural")):
        if not _has_supportive_tool(result, "foldseek"):
            categories.append("missing_structure")
    if (
        result.get("reaction_check_status") != "supported"
        or "reaction-level confirmation" in text
        or "substrate/cofactor" in text
    ):
        categories.append("missing_reaction_evidence")
    if any(term in text for term in ("domain", "active-site", "active site", "motif", "catalytic residue")):
        if not result.get("domain_evidence"):
            categories.append("missing_domain_or_active_site")
    if result.get("literature_support_level") in {"none", "snippet-only"}:
        categories.append("external_evidence_weak")
    if result.get("document_gaps") or "no usable document" in text:
        categories.append("external_evidence_weak")
    if result.get("conflicting_evidence") or any(
        str(item.get("tool_verdict") or "") == "conflicting"
        for item in result.get("tool_verdicts", []) or []
        if isinstance(item, Mapping)
    ):
        categories.append("tool_conflict")

    if not categories:
        categories.append("missing_reaction_evidence")
    return list(dict.fromkeys(categories))


def display_review_reasons(result: Mapping[str, Any]) -> list[str]:
    existing = result.get("review_reason_categories") or []
    categories = [str(item) for item in existing if str(item).strip()] or classify_review_reasons(result)
    return [REVIEW_REASON_LABELS.get(item, item.replace("_", " ")) for item in categories]


def _combined_text(result: Mapping[str, Any]) -> str:
    fields: list[Any] = [
        result.get("curation_reason"),
        result.get("final_decision_reason"),
        result.get("confidence_reason"),
        result.get("reaction_check_reason"),
        result.get("document_support_summary"),
        result.get("abstract_support_summary"),
        result.get("overall_rationale"),
        *(result.get("evidence_gaps") or []),
        *(result.get("failed_checks") or []),
        *(result.get("not_evaluated_checks") or []),
        *(result.get("recommended_next_actions") or []),
        *(result.get("decision_path") or []),
    ]
    return " ".join(str(item) for item in fields if item).lower()


def _has_supportive_tool(result: Mapping[str, Any], tool: str) -> bool:
    return any(
        isinstance(item, Mapping)
        and item.get("tool") == tool
        and item.get("tool_verdict") == "supportive"
        for item in result.get("tool_verdicts", []) or []
    )
