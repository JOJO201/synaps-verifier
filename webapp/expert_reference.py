from __future__ import annotations

import csv
from pathlib import Path
from typing import Any, Mapping


PROTEIN_COLUMNS = ("protein_id", "protein", "id", "gene_id", "accession")
CALL_COLUMNS = ("expected_call", "manual_call", "expert_call", "final_call", "ec", "ec_number")
DECISION_COLUMNS = (
    "expected_decision",
    "manual_decision",
    "expert_decision",
    "curation_decision",
    "decision",
)
NOTES_COLUMNS = ("notes", "comment", "comments", "rationale")


def load_expert_reference(path: str | Path | None) -> dict[str, dict[str, str]]:
    if not path:
        return {}
    source = Path(path)
    if not source.exists():
        return {}
    delimiter = "\t" if source.suffix.lower() in {".tsv", ".txt"} else ","
    with source.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        rows: dict[str, dict[str, str]] = {}
        for raw_row in reader:
            row = {str(key or "").strip().lower(): str(value or "").strip() for key, value in raw_row.items()}
            protein_id = _first(row, PROTEIN_COLUMNS)
            if not protein_id:
                continue
            rows[protein_id] = {
                "protein_id": protein_id,
                "expected_call": _first(row, CALL_COLUMNS),
                "expected_decision": _normalize_decision(_first(row, DECISION_COLUMNS)),
                "notes": _first(row, NOTES_COLUMNS),
            }
        return rows


def compare_to_expert(result: Mapping[str, Any], reference: Mapping[str, Mapping[str, str]]) -> dict[str, str]:
    protein_id = str(result.get("protein_id") or "")
    expected = reference.get(protein_id)
    if not expected:
        return {
            "protein_id": protein_id,
            "expert_expected_call": "",
            "expert_expected_decision": "",
            "expert_match_status": "no_reference",
            "expert_notes": "",
        }

    expected_call = expected.get("expected_call", "")
    expected_decision = expected.get("expected_decision", "")
    predicted_call = str(result.get("display_final_call") or result.get("final_call") or "")
    predicted_decision = str(result.get("display_curation_decision") or result.get("curation_decision") or "").upper()

    call_match = bool(expected_call) and _normalize_call(expected_call) == _normalize_call(predicted_call)
    decision_match = bool(expected_decision) and expected_decision == predicted_decision
    if call_match and (decision_match or not expected_decision):
        status = "match"
    elif call_match:
        status = "call_match_decision_differs"
    elif decision_match:
        status = "decision_match_call_differs"
    else:
        status = "mismatch"

    false_upgrade = (
        predicted_decision == "SEAL"
        and expected_decision in {"REVIEW", "REJECT"}
    )
    if false_upgrade:
        status = "false_upgrade"

    return {
        "protein_id": protein_id,
        "expert_expected_call": expected_call,
        "expert_expected_decision": expected_decision,
        "expert_match_status": status,
        "expert_notes": expected.get("notes", ""),
    }


def expert_summary(results: list[Mapping[str, Any]], reference: Mapping[str, Mapping[str, str]]) -> dict[str, int | float | str]:
    comparisons = [compare_to_expert(result, reference) for result in results]
    covered = [item for item in comparisons if item["expert_match_status"] != "no_reference"]
    false_upgrades = [item for item in comparisons if item["expert_match_status"] == "false_upgrade"]
    matches = [item for item in covered if item["expert_match_status"] == "match"]
    return {
        "expert_reference_provided": "yes" if reference else "no",
        "expert_reference_total": len(reference),
        "expert_compared_proteins": len(covered),
        "expert_matches": len(matches),
        "expert_mismatches": len([item for item in covered if item["expert_match_status"] == "mismatch"]),
        "expert_false_upgrades": len(false_upgrades),
        "expert_match_rate_percent": round((len(matches) / len(covered)) * 100, 1) if covered else 0.0,
    }


def _first(row: Mapping[str, str], columns: tuple[str, ...]) -> str:
    for column in columns:
        value = row.get(column, "")
        if value:
            return value
    return ""


def _normalize_decision(value: str) -> str:
    text = value.strip().upper()
    if text in {"SEALED", "ACCEPT", "ACCEPTED"}:
        return "SEAL"
    if text in {"UNCERTAIN", "MANUAL_REVIEW", "NEEDS_REVIEW"}:
        return "REVIEW"
    if text in {"REJECTED"}:
        return "REJECT"
    return text if text in {"SEAL", "REVIEW", "REJECT"} else ""


def _normalize_call(value: str) -> str:
    return value.strip().lower().replace("ec:", "").replace(" ", "")
