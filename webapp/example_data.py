from __future__ import annotations

import csv
from pathlib import Path

from .config import EXAMPLE_ROOT, RAW_TOOL_FILENAMES, REPO_ROOT


DEMO_CASE_ROOT = REPO_ROOT / "outputs" / "manual-20260608-synaps-demo-test-cases"
DEMO_CASE_TSV = DEMO_CASE_ROOT / "synaps_demo_10_hypothetical_essential.tsv"
DEMO_CASE_SUMMARY_TSV = DEMO_CASE_ROOT / "synaps_demo_test_cases.tsv"


def get_example_manifest() -> dict[str, Path]:
    tool_dir = EXAMPLE_ROOT / "tool_predictions"
    processed_dir = EXAMPLE_ROOT / "processed_input"
    return {
        "compiled_json": DEMO_CASE_TSV,
        "demo_summary": DEMO_CASE_ROOT / "synaps_demo_test_cases.tsv",
        "demo_ids": DEMO_CASE_ROOT / "synaps_demo_test_case_ids.txt",
        "legacy_compiled_json": tool_dir / "20_unknown_function_bacteria_ALL_ANNOTATIONS.json",
        "mapping_file": processed_dir / "20_unknown_function_bacteria_protein_ID_map.json",
        "enzyme_ids": EXAMPLE_ROOT / "20_unknown_function_bacteria_enzymes_proteinIDs.txt",
        **{tool: tool_dir / filename for tool, filename in RAW_TOOL_FILENAMES.items()},
    }


def load_demo_case_summaries(limit: int = 10) -> list[dict[str, object]]:
    if not DEMO_CASE_SUMMARY_TSV.exists():
        return []

    cases: list[dict[str, object]] = []
    with DEMO_CASE_SUMMARY_TSV.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            tools = [item for item in row.get("tools_present", "").split(",") if item]
            full_ecs = [item for item in row.get("full_ec_candidates", "").split(",") if item]
            partial_ecs = [item for item in row.get("partial_ec_candidates", "").split(",") if item]
            cases.append(
                {
                    **row,
                    "tools": tools,
                    "full_ecs": full_ecs,
                    "partial_ecs": partial_ecs,
                    "primary_ec": full_ecs[0] if full_ecs else (partial_ecs[0] if partial_ecs else "no EC"),
                    "evidence_label": _evidence_label(row, tools, full_ecs),
                }
            )
            if len(cases) >= limit:
                break
    return cases


def _evidence_label(row: dict[str, str], tools: list[str], full_ecs: list[str]) -> str:
    if "blast" in tools and "foldseek" in tools and full_ecs:
        return "homology + structure"
    if set(tools).issubset({"deepgose", "proteinfer", "protrek", "clean"}) and full_ecs:
        return "ML/PLM candidate"
    if not full_ecs and row.get("partial_ec_candidates"):
        return "family-level only"
    if not full_ecs:
        return "low evidence"
    return "mixed evidence"
