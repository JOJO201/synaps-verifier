from __future__ import annotations

import argparse
import json
import sys
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from . import config
from .db import create_job, get_job, init_db, update_job
from .example_data import get_example_manifest
from .exporters import export_results, export_static_report
from .job_runner import run_job
from .schemas import VerificationResult


MANIFEST_FILENAME = "synaps_verifier_manifest.json"
DEFAULT_TOOLS = list(config.TOOL_LABELS.keys())
DEFAULT_RERUN_TOOLS = ["blast", "trembl", "diamond", "kofamscan", "foldseek", "folddisco"]
DEFAULT_DOMAIN_SCAN_TOOLS = ["interproscan", "pfam", "prosite"]


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    init_db()
    try:
        if args.command == "run-example":
            return _run_example(args)
        if args.command == "run":
            return _run_inputs(args)
        if args.command == "resume":
            return _resume(args)
        if args.command == "export":
            return _export(args)
        if args.command == "status":
            return _status(args)
    except SystemExit:
        raise
    except Exception as exc:  # noqa: BLE001
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    parser.print_help()
    return 2


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="synaps-verifier",
        description="Batch runner for the SYNAPS protein-function verification workflow.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    run_example = subparsers.add_parser(
        "run-example", help="Run the packaged SYNAPS demo dataset."
    )
    _add_run_options(run_example)

    run = subparsers.add_parser(
        "run", help="Run verification on compiled JSON or raw SYNAPS tool outputs."
    )
    _add_run_options(run)
    input_group = run.add_mutually_exclusive_group(required=True)
    input_group.add_argument("--compiled-json", type=Path, help="Compiled *_ALL_ANNOTATIONS.json or TSV-like compiled SYNAPS output.")
    input_group.add_argument("--raw-dir", type=Path, help="Directory containing raw SYNAPS tool output files.")
    run.add_argument("--mapping-file", type=Path, help="protein_ID_map.json for raw inputs and active-site checks.")
    run.add_argument("--enzyme-ids", type=Path, help="Optional *_enzymes_proteinIDs.txt filter.")
    run.add_argument("--expert-reference", type=Path, help="Optional expert reference TSV for benchmark comparison.")

    resume = subparsers.add_parser(
        "resume", help="Resume a previous run, skipping proteins already saved in SQLite."
    )
    resume.add_argument("--run", dest="run_dir", required=True, type=Path, help="Run/output directory containing synaps_verifier_manifest.json.")
    resume.add_argument("--mode", choices=["mock", "openai"], help="Override verifier mode stored in the manifest.")

    export = subparsers.add_parser(
        "export", help="Regenerate JSON/TSV/static HTML exports from an existing run."
    )
    export.add_argument("--run", dest="run_dir", required=True, type=Path, help="Run/output directory.")

    status = subparsers.add_parser("status", help="Print a compact run summary.")
    status.add_argument("--run", dest="run_dir", required=True, type=Path, help="Run/output directory.")
    return parser


def _add_run_options(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--out", required=True, type=Path, help="Output directory for manifest, SQLite-backed job outputs, and exports.")
    parser.add_argument("--job-name", default="", help="Human-readable job name.")
    parser.add_argument("--job-id", default="", help="Stable job id. Defaults to a generated id.")
    parser.add_argument("--species", default="multispecies", help="Species/organism label.")
    parser.add_argument("--mode", choices=["mock", "openai"], default="mock", help="Verifier mode. Use mock for local smoke tests.")
    parser.add_argument("--profile", choices=["scalable", "thorough"], default="scalable", help="Execution profile.")
    parser.add_argument("--tools", default="all", help="Comma-separated selected tools, or 'all'.")
    parser.add_argument("--limit", type=int, default=0, help="Optional max proteins to process.")
    parser.add_argument("--min-tool-results", type=int, default=1, help="Skip proteins with fewer completed tool-result summaries.")
    parser.add_argument("--force", action="store_true", help="Allow overwriting an existing CLI manifest in --out.")
    parser.add_argument("--force-llm", action="store_true", help="Force external retrieval + LLM adjudication for all proteins in OpenAI mode.")
    parser.add_argument("--enable-local-reruns", action="store_true", help="Allow local BLAST/Foldseek/etc reruns for REVIEW proteins.")
    parser.add_argument("--rerun-tools", default="all", help="Comma-separated rerun tools, or 'all'.")
    parser.add_argument("--max-followup-rounds", type=int, default=3, help="Bounded follow-up rounds, max 3.")
    parser.add_argument("--enable-domain-scans", action="store_true", help="Allow optional local InterPro/Pfam/PROSITE scans.")
    parser.add_argument("--domain-scan-tools", default="all", help="Comma-separated domain scan tools, or 'all'.")
    parser.add_argument("--disable-active-site-checks", action="store_true", help="Disable UniProt active/binding-site conservation check.")
    parser.add_argument("--disable-external-apis", action="store_true", help="Disable lightweight UniProt/Rhea/InterPro/PROSITE/KEGG/QuickGO API evidence lookups.")


def _run_example(args: argparse.Namespace) -> int:
    manifest = _base_manifest(args)
    manifest["input_mode"] = "example"
    return _prepare_and_run(manifest, args)


def _run_inputs(args: argparse.Namespace) -> int:
    manifest = _base_manifest(args)
    if args.expert_reference:
        manifest["expert_reference"] = str(_required_file(args.expert_reference, "expert reference"))

    if args.compiled_json:
        manifest.update(
            {
                "input_mode": "compiled",
                "compiled_json": str(_required_file(args.compiled_json, "compiled JSON")),
                "mapping_file": str(args.mapping_file) if args.mapping_file else "",
                "enzyme_ids": str(args.enzyme_ids) if args.enzyme_ids else "",
            }
        )
    else:
        raw_dir = _required_dir(args.raw_dir, "raw SYNAPS output directory")
        selected_tools = list(manifest["selected_tools"])
        tool_files = _discover_raw_tool_files(raw_dir, selected_tools)
        if not tool_files:
            raise ValueError(f"No selected tool files were found in {raw_dir}")
        manifest["selected_tools"] = list(tool_files.keys())
        mapping_file = args.mapping_file or _find_first(
            raw_dir,
            ["protein_ID_map.json", "*protein_ID_map.json", "*proteinIDs_map.json"],
        )
        if not mapping_file:
            raise ValueError("Raw mode requires --mapping-file or a protein_ID_map.json in --raw-dir.")
        enzyme_ids = args.enzyme_ids or _find_first(
            raw_dir,
            ["*_enzymes_proteinIDs.txt", "*proteinIDs.txt"],
        )
        manifest.update(
            {
                "input_mode": "raw",
                "mapping_file": str(mapping_file),
                "enzyme_ids": str(enzyme_ids) if enzyme_ids else "",
                "tool_files": {tool: str(path) for tool, path in tool_files.items()},
            }
        )
    return _prepare_and_run(manifest, args)


def _resume(args: argparse.Namespace) -> int:
    manifest = _load_manifest(args.run_dir)
    if args.mode:
        manifest["verifier_mode"] = args.mode
    manifest["resume_completed"] = True
    _write_manifest(args.run_dir, manifest)
    _ensure_job_record(manifest, status="queued")
    update_job(
        str(manifest["job_id"]),
        status="queued",
        error_message="",
        current_protein_id="",
    )
    results = run_job(
        job_id=str(manifest["job_id"]),
        manifest=manifest,
        verifier_mode=str(manifest.get("verifier_mode", "mock")),
    )
    _print_run_summary(args.run_dir, manifest, results)
    return 0


def _export(args: argparse.Namespace) -> int:
    manifest = _load_manifest(args.run_dir)
    results_path = args.run_dir / "verification_results.json"
    if not results_path.exists():
        raise ValueError(f"No verification_results.json found in {args.run_dir}")
    payload = json.loads(results_path.read_text())
    results = [VerificationResult.model_validate(item) for item in payload]
    export_results(
        args.run_dir,
        results,
        expert_reference_path=manifest.get("expert_reference") or None,
    )
    export_static_report(
        args.run_dir,
        _job_payload(manifest),
        results,
    )
    _print_run_summary(args.run_dir, manifest, results)
    return 0


def _status(args: argparse.Namespace) -> int:
    manifest = _load_manifest(args.run_dir)
    results_path = args.run_dir / "verification_results.json"
    results: list[VerificationResult] = []
    if results_path.exists():
        results = [
            VerificationResult.model_validate(item)
            for item in json.loads(results_path.read_text())
        ]
    _print_run_summary(args.run_dir, manifest, results)
    return 0


def _prepare_and_run(manifest: dict[str, Any], args: argparse.Namespace) -> int:
    out_dir = Path(manifest["job_dir"])
    manifest_path = out_dir / MANIFEST_FILENAME
    if manifest_path.exists() and not args.force:
        raise ValueError(
            f"{manifest_path} already exists. Use 'synaps-verifier resume --run {out_dir}' "
            "or pass --force for a new run."
        )
    _write_manifest(out_dir, manifest)
    _ensure_job_record(manifest, status="queued")
    if manifest.get("verifier_mode") == "openai" and not config.OPENAI_API_KEY:
        raise ValueError("OPENAI_API_KEY is missing. Use --mode mock for a local smoke test.")
    results = run_job(
        job_id=str(manifest["job_id"]),
        manifest=manifest,
        verifier_mode=str(manifest.get("verifier_mode", "mock")),
    )
    _print_run_summary(out_dir, manifest, results)
    return 0


def _base_manifest(args: argparse.Namespace) -> dict[str, Any]:
    out_dir = args.out.resolve()
    selected_tools = _parse_list(args.tools, DEFAULT_TOOLS)
    profile = str(args.profile)
    enable_local_reruns = bool(args.enable_local_reruns or profile == "thorough")
    enable_domain_scans = bool(args.enable_domain_scans or profile == "thorough")
    enable_active_site_checks = not bool(args.disable_active_site_checks)
    enable_external_api_evidence = not bool(args.disable_external_apis)
    rerun_tools = _parse_list(args.rerun_tools, DEFAULT_RERUN_TOOLS)
    domain_scan_tools = _parse_list(args.domain_scan_tools, DEFAULT_DOMAIN_SCAN_TOOLS)
    job_id = args.job_id.strip() or f"cli_{uuid.uuid4().hex[:12]}"
    return {
        "job_id": job_id,
        "job_dir": str(out_dir),
        "job_name": args.job_name.strip() or out_dir.name or job_id,
        "species": args.species.strip() or "multispecies",
        "selected_tools": selected_tools,
        "verifier_mode": args.mode,
        "profile": profile,
        "enable_local_reruns": enable_local_reruns,
        "force_llm_adjudication": bool(args.force_llm),
        "rerun_tools": rerun_tools if enable_local_reruns else [],
        "max_followup_rounds": min(3, max(2, int(args.max_followup_rounds or 3))),
        "enable_domain_scans": enable_domain_scans,
        "enable_active_site_checks": enable_active_site_checks,
        "enable_external_api_evidence": enable_external_api_evidence,
        "domain_scan_tools": domain_scan_tools if enable_domain_scans else [],
        "min_tool_results_per_protein": max(1, int(args.min_tool_results or 1)),
        "max_proteins": max(0, int(args.limit or 0)),
        "ref_dir": str(config.REFERENCE_DIR),
        "min_probabilities": {
            "clean": 0.5,
            "deepgose": 0.5,
            "proteinfer": 0.5,
            "protrek": 0.5,
        },
        "created_by": "synaps-verifier-cli",
        "created_at": datetime.now(timezone.utc).isoformat(),
    }


def _ensure_job_record(manifest: dict[str, Any], *, status: str) -> None:
    job_id = str(manifest["job_id"])
    if get_job(job_id):
        update_job(
            job_id,
            status=status,
            error_message="",
            current_protein_id="",
            progress_current=0,
        )
        return
    create_job(
        job_id=job_id,
        name=str(manifest.get("job_name") or job_id),
        species=str(manifest.get("species") or "multispecies"),
        verifier_mode=str(manifest.get("verifier_mode") or "mock"),
        selected_tools=list(manifest.get("selected_tools") or []),
        input_manifest=manifest,
    )


def _discover_raw_tool_files(raw_dir: Path, selected_tools: list[str]) -> dict[str, Path]:
    discovered: dict[str, Path] = {}
    for tool in selected_tools:
        filename = config.RAW_TOOL_FILENAMES.get(tool)
        if not filename:
            continue
        path = raw_dir / filename
        if path.exists():
            discovered[tool] = path
    return discovered


def _find_first(root: Path, patterns: list[str]) -> Path | None:
    for pattern in patterns:
        direct = root / pattern
        if "*" not in pattern and direct.exists():
            return direct
        matches = sorted(root.glob(pattern))
        if matches:
            return matches[0]
    return None


def _parse_list(value: str, default: list[str]) -> list[str]:
    if not value or value.strip().lower() == "all":
        return list(default)
    items = [item.strip().lower() for item in value.split(",") if item.strip()]
    return list(dict.fromkeys(items))


def _write_manifest(out_dir: Path, manifest: dict[str, Any]) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / MANIFEST_FILENAME).write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False, sort_keys=True)
    )


def _load_manifest(run_dir: Path) -> dict[str, Any]:
    manifest_path = run_dir / MANIFEST_FILENAME
    if not manifest_path.exists():
        raise ValueError(f"No {MANIFEST_FILENAME} found in {run_dir}")
    return json.loads(manifest_path.read_text())


def _job_payload(manifest: dict[str, Any]) -> dict[str, Any]:
    return {
        "id": manifest.get("job_id", "cli_run"),
        "name": manifest.get("job_name") or manifest.get("job_id") or "SYNAPS CLI run",
        "species": manifest.get("species") or "multispecies",
        "verifier_mode": manifest.get("verifier_mode") or "mock",
        "expert_reference": manifest.get("expert_reference", ""),
    }


def _print_run_summary(
    run_dir: Path, manifest: dict[str, Any], results: list[VerificationResult]
) -> None:
    counts: dict[str, int] = {}
    for result in results:
        counts[result.curation_decision] = counts.get(result.curation_decision, 0) + 1
    full_ec = sum(1 for result in results if result.final_call_type == "full_ec")
    followup = sum(1 for result in results if result.followup_triggered)
    print(f"Run: {manifest.get('job_name')} ({manifest.get('job_id')})")
    print(f"Output: {run_dir}")
    print(f"Proteins: {len(results)}")
    print(
        "Decisions: "
        + ", ".join(f"{key}={counts.get(key, 0)}" for key in ["SEAL", "REVIEW", "REJECT"])
    )
    print(f"Full EC calls: {full_ec}")
    print(f"Follow-up triggered: {followup}")
    if results:
        print(f"Static report: {run_dir / 'verification_static_report.html'}")


def _required_file(path: Path, label: str) -> Path:
    path = path.resolve()
    if not path.exists() or not path.is_file():
        raise ValueError(f"Missing {label}: {path}")
    return path


def _required_dir(path: Path, label: str) -> Path:
    path = path.resolve()
    if not path.exists() or not path.is_dir():
        raise ValueError(f"Missing {label}: {path}")
    return path


if __name__ == "__main__":
    raise SystemExit(main())
