from __future__ import annotations

import json
import csv
import hashlib
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Mapping, NamedTuple

from . import config
from .normalizer import normalize_inputs
from .schemas import FollowUpAction, FollowUpEvidence, ProteinPacket
from .trembl_api import fetch_tr_embl_annotations


class LocalToolResult(NamedTuple):
    action: FollowUpAction
    evidence: list[FollowUpEvidence]
    predictions: list[dict[str, Any]]


def _blast_profile_from_plan(plan: Mapping[str, Any] | None) -> dict[str, Any]:
    profiles: dict[str, dict[str, Any]] = {
        "standard": {
            "evalue": str(config.BLAST_RERUN_EVALUE),
            "min_qcov": float(config.BLAST_RERUN_MIN_QCOV),
            "min_pident": float(config.BLAST_RERUN_MIN_PIDENT_FOR_EVIDENCE),
            "max_targets": int(config.BLAST_RERUN_MAX_TARGET_SEQS),
            "bitscore_floor": 50.0,
        },
        "relaxed_homology": {
            "evalue": "1e-2",
            "min_qcov": 30.0,
            "min_pident": 25.0,
            "max_targets": 100,
            "bitscore_floor": 40.0,
        },
        "candidate_focused": {
            "evalue": "1e-3",
            "min_qcov": 35.0,
            "min_pident": 30.0,
            "max_targets": 75,
            "bitscore_floor": 45.0,
        },
        "strict_curated": {
            "evalue": "1e-5",
            "min_qcov": 70.0,
            "min_pident": 50.0,
            "max_targets": 25,
            "bitscore_floor": 80.0,
        },
        "unreviewed_expansion": {
            "evalue": "1e-2",
            "min_qcov": 25.0,
            "min_pident": 25.0,
            "max_targets": 100,
            "bitscore_floor": 40.0,
        },
    }
    name = str((plan or {}).get("profile") or "standard")
    values = dict(profiles.get(name, profiles["standard"]))
    values["name"] = name if name in profiles else "standard"
    values["reason"] = str((plan or {}).get("reason") or "Default sequence-homology rerun profile.")
    values["feedback_used"] = list((plan or {}).get("feedback_used") or [])
    values["candidate_focus"] = list((plan or {}).get("candidate_focus") or [])
    return values


def _foldseek_profile_from_plan(plan: Mapping[str, Any] | None) -> dict[str, Any]:
    profiles: dict[str, dict[str, Any]] = {
        "standard": {
            "max_targets": int(config.FOLDSEEK_RERUN_MAX_TARGET_SEQS),
            "min_bits": float(config.FOLDSEEK_RERUN_MIN_BITS_FOR_EVIDENCE),
            "min_qtmscore": float(config.FOLDSEEK_RERUN_MIN_QTMSCORE_FOR_EVIDENCE),
            "min_ttmscore": float(config.FOLDSEEK_RERUN_MIN_TTMSCORE_FOR_EVIDENCE),
        },
        "relaxed_structure": {
            "max_targets": 100,
            "min_bits": 50.0,
            "min_qtmscore": 0.35,
            "min_ttmscore": 0.35,
        },
        "candidate_focused_structure": {
            "max_targets": 75,
            "min_bits": 70.0,
            "min_qtmscore": 0.45,
            "min_ttmscore": 0.45,
        },
        "strict_structure": {
            "max_targets": 25,
            "min_bits": 150.0,
            "min_qtmscore": 0.75,
            "min_ttmscore": 0.75,
        },
    }
    name = str((plan or {}).get("profile") or "standard")
    values = dict(profiles.get(name, profiles["standard"]))
    values["name"] = name if name in profiles else "standard"
    values["reason"] = str((plan or {}).get("reason") or "Default structure rerun profile.")
    values["feedback_used"] = list((plan or {}).get("feedback_used") or [])
    values["candidate_focus"] = list((plan or {}).get("candidate_focus") or [])
    return values


def check_blast_capability() -> tuple[bool, str]:
    if not _command_available(config.BLASTP_BIN):
        return False, f"{config.BLASTP_BIN} not found"
    if not _path_or_prefix_exists(config.BLAST_DB_PATH):
        return False, f"BLAST database was not found at {config.BLAST_DB_PATH}"
    return True, "blastp and BLAST database are available"


def check_trembl_capability() -> tuple[bool, str]:
    if not config.TREMBL_BLAST_DB_PATH:
        return False, "TrEMBL BLAST database is not configured"
    if not _command_available(config.BLASTP_BIN):
        return False, f"{config.BLASTP_BIN} not found"
    if not _path_or_prefix_exists(config.TREMBL_BLAST_DB_PATH):
        return False, f"TrEMBL BLAST database was not found at {config.TREMBL_BLAST_DB_PATH}"
    required_maps = [
        config.TREMBL_REF_DIR / "trembl_go_dict.json",
        config.TREMBL_REF_DIR / "trembl_ec_dict.json",
        config.TREMBL_REF_DIR / "trembl_rhea_dict.json",
    ]
    if not all(path.exists() for path in required_maps):
        if config.ENABLE_TREMBL_API_MAPPING:
            return (
                True,
                "TrEMBL DB is available; missing GO/EC/Rhea maps will be filled on-demand from UniProt REST and cached locally",
            )
        return (
            False,
            "TrEMBL DB exists, but TrEMBL GO/EC/Rhea mapping JSON files are not configured",
        )
    return True, "blastp, TrEMBL database, and TrEMBL annotation maps are available"


def check_foldseek_capability() -> tuple[bool, str]:
    if not _command_available(config.FOLDSEEK_BIN):
        return False, f"{config.FOLDSEEK_BIN} not found"
    if not _path_or_prefix_exists(config.FOLDSEEK_DB_PATH):
        return False, f"Foldseek database was not found at {config.FOLDSEEK_DB_PATH}"
    return True, "foldseek and Foldseek database are available"


def check_interproscan_capability() -> tuple[bool, str]:
    if not _command_available(config.INTERPROSCAN_BIN):
        return False, f"{config.INTERPROSCAN_BIN} not found"
    return True, "InterProScan is available"


def check_pfam_capability() -> tuple[bool, str]:
    if not _command_available(config.HMMSEARCH_BIN):
        return False, f"{config.HMMSEARCH_BIN} not found"
    if str(config.PFAM_HMM_PATH) in {"", "."} or not config.PFAM_HMM_PATH.exists():
        return False, f"Pfam HMM file was not found at {config.PFAM_HMM_PATH}"
    return True, "hmmsearch and Pfam HMM file are available"


def check_prosite_capability() -> tuple[bool, str]:
    if str(config.PROSITE_PATTERNS_PATH) in {"", "."} or not config.PROSITE_PATTERNS_PATH.exists():
        return False, f"PROSITE pattern file was not found at {config.PROSITE_PATTERNS_PATH}"
    return True, "PROSITE motif pattern file is available"


def check_diamond_capability() -> tuple[bool, str]:
    if not _command_available(config.DIAMOND_BIN):
        return False, f"{config.DIAMOND_BIN} not found"
    if str(config.DIAMOND_DB_PATH) in {"", "."} or not _path_or_prefix_exists(config.DIAMOND_DB_PATH):
        return False, f"DIAMOND database was not found at {config.DIAMOND_DB_PATH}"
    return True, "diamond and DIAMOND database are available"


def check_kofamscan_capability() -> tuple[bool, str]:
    if not _command_available(config.KOFAMSCAN_BIN):
        return False, f"{config.KOFAMSCAN_BIN} not found"
    if str(config.KOFAM_PROFILE_DIR) in {"", "."} or not config.KOFAM_PROFILE_DIR.exists():
        return False, f"KOfam profile directory was not found at {config.KOFAM_PROFILE_DIR}"
    if str(config.KOFAM_KO_LIST_PATH) in {"", "."} or not config.KOFAM_KO_LIST_PATH.exists():
        return False, f"KOfam KO list was not found at {config.KOFAM_KO_LIST_PATH}"
    return True, "KofamScan profiles and KO list are available"


def check_folddisco_capability() -> tuple[bool, str]:
    if not _command_available(config.FOLDDISCO_BIN):
        return False, f"{config.FOLDDISCO_BIN} not found"
    if str(config.FOLDDISCO_INDEX_PATH) in {"", "."} or not _path_or_prefix_exists(config.FOLDDISCO_INDEX_PATH):
        return False, f"Folddisco index was not found at {config.FOLDDISCO_INDEX_PATH}"
    return True, "Folddisco and structural motif index are available"


def database_profile() -> dict[str, str | bool]:
    return {
        "blast_label": config.BLAST_DB_LABEL,
        "blast_is_demo": config.BLAST_DB_LABEL.lower() == "demo",
        "blast_path": str(config.BLAST_DB_PATH),
        "trembl_label": config.TREMBL_DB_LABEL,
        "trembl_is_configured": bool(config.TREMBL_BLAST_DB_PATH),
        "trembl_path": str(config.TREMBL_BLAST_DB_PATH or ""),
        "trembl_ref_dir": str(config.TREMBL_REF_DIR),
        "foldseek_label": config.FOLDSEEK_DB_LABEL,
        "foldseek_is_demo": config.FOLDSEEK_DB_LABEL.lower() == "demo",
        "foldseek_path": str(config.FOLDSEEK_DB_PATH),
        "diamond_label": config.DIAMOND_DB_LABEL,
        "diamond_path": str(config.DIAMOND_DB_PATH),
        "kofam_profile_dir": str(config.KOFAM_PROFILE_DIR),
        "kofam_ko_list": str(config.KOFAM_KO_LIST_PATH),
        "folddisco_index": str(config.FOLDDISCO_INDEX_PATH),
        "trembl_api_mapping": config.ENABLE_TREMBL_API_MAPPING,
        "trembl_api_cache": str(config.TREMBL_API_CACHE_PATH),
    }


def run_blast_rerun(
    *,
    packet: ProteinPacket,
    mapping_file: Path | None,
    output_dir: Path,
    ref_dir: Path,
    min_probabilities: Mapping[str, float] | None = None,
    rerun_plan: Mapping[str, Any] | None = None,
) -> LocalToolResult:
    trigger = "REVIEW result still lacks enough sequence-homology evidence after existing-output checks."
    profile = _blast_profile_from_plan(rerun_plan)
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = output_dir / "blast_rerun_metadata.json"

    ok, message = check_blast_capability()
    if not ok:
        action = FollowUpAction(
            action_type="blast_rerun",
            status="unavailable",
            trigger=trigger,
            summary=message,
            next_tool_if_unresolved="Install blastp and provide a Swiss-Prot/TrEMBL BLAST database.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=message)
        return LocalToolResult(action, [], [])

    query_record = _query_record(packet, mapping_file)
    if not query_record:
        action = FollowUpAction(
            action_type="blast_rerun",
            status="unavailable",
            trigger=trigger,
            summary="Query sequence was unavailable, so BLAST could not be re-run.",
            next_tool_if_unresolved="Provide protein_ID_map.json or FASTA sequence input for rerun.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=action.summary)
        return LocalToolResult(action, [], [])

    query_fasta = output_dir / "query.fasta"
    raw_path = output_dir / "blast_rerun_raw.tsv"
    annotated_path = output_dir / "blast_rerun_annotated.tsv"
    _write_query_fasta(query_fasta, query_record, packet)
    cache_dir = _tool_cache_dir("blast", _blast_cache_key(query_record, profile))
    cached = _load_cached_blast_result(
        cache_dir=cache_dir,
        output_dir=output_dir,
        packet=packet,
        mapping_file=mapping_file,
        ref_dir=ref_dir,
        min_probabilities=min_probabilities,
        rerun_profile=profile,
    )
    if cached is not None:
        return cached

    command = [
        config.BLASTP_BIN,
        "-query",
        str(query_fasta),
        "-out",
        str(raw_path),
        "-db",
        str(config.BLAST_DB_PATH),
        "-evalue",
        str(profile["evalue"]),
        "-word_size",
        "3",
        "-matrix",
        "BLOSUM62",
        "-max_target_seqs",
        str(profile["max_targets"]),
        "-qcov_hsp_perc",
        str(profile["min_qcov"]),
        "-outfmt",
        "6 qseqid sseqid pident length qstart qend sstart send qcovs qcovhsp evalue bitscore",
        "-num_threads",
        "2",
    ]
    run = _run_command(command, timeout_seconds=config.BLAST_RERUN_TIMEOUT_SECONDS)
    output_files = [str(path) for path in (query_fasta, raw_path, annotated_path, metadata_path)]
    command_summary = _command_summary(command)
    if run["exit_code"] != 0:
        action = FollowUpAction(
            action_type="blast_rerun",
            status="failed",
            trigger=trigger,
            input_source=str(query_fasta),
            summary=_stderr_summary("BLAST rerun failed", run),
            next_tool_if_unresolved="Inspect the BLAST command/database and rerun the job.",
            command_summary=command_summary,
            exit_code=run["exit_code"],
            runtime_seconds=run["runtime_seconds"],
            output_files=output_files,
        )
        _write_metadata(metadata_path, action=action, stderr=run["stderr"], stdout=run["stdout"])
        return LocalToolResult(action, [], [])

    if not raw_path.exists() or raw_path.stat().st_size == 0:
        action = FollowUpAction(
            action_type="blast_rerun",
            status="skipped",
            trigger=trigger,
            input_source=str(query_fasta),
            summary="BLAST rerun completed but returned no hits.",
            next_tool_if_unresolved="Try a broader database, lower recall threshold, or a profile-HMM search.",
            command_summary=command_summary,
            exit_code=run["exit_code"],
            runtime_seconds=run["runtime_seconds"],
            output_files=output_files,
            new_hits_count=0,
        )
        _write_metadata(metadata_path, action=action, stderr=run["stderr"], stdout=run["stdout"])
        return LocalToolResult(action, [], [])

    annotate = _run_command(
        [
            sys.executable,
            str(config.REPO_ROOT / "bin" / "uniprot2function_blast.py"),
            "-b",
            str(raw_path),
            "-o",
            str(annotated_path),
            "-r",
            str(ref_dir),
        ],
        timeout_seconds=60,
    )
    if annotate["exit_code"] != 0:
        try:
            _annotate_blast_raw(raw_path, annotated_path, ref_dir)
            annotate = {
                **annotate,
                "exit_code": 0,
                "stdout": annotate["stdout"] + "\nUsed built-in fallback BLAST annotator.",
            }
        except Exception as exc:  # noqa: BLE001
            action = FollowUpAction(
                action_type="blast_rerun",
                status="failed",
                trigger=trigger,
                input_source=str(raw_path),
                summary=f"{_stderr_summary('BLAST annotation failed', annotate)}; fallback failed: {exc}",
                next_tool_if_unresolved="Verify reference_files mappings and rerun BLAST annotation.",
                command_summary=command_summary,
                exit_code=annotate["exit_code"],
                runtime_seconds=run["runtime_seconds"] + annotate["runtime_seconds"],
                output_files=output_files,
            )
            _write_metadata(
                metadata_path,
                action=action,
                stderr=run["stderr"] + "\n" + annotate["stderr"],
                stdout=run["stdout"] + "\n" + annotate["stdout"],
            )
            return LocalToolResult(action, [], [])

    rows = _read_tsv_dicts(annotated_path)
    useful_rows = [row for row in rows if _useful_blast_row(row, profile)]
    predictions = _normalized_predictions(
        tool="blast",
        annotated_path=annotated_path,
        mapping_file=mapping_file,
        ref_dir=ref_dir,
        protein_id=packet.protein_id,
        min_probabilities=min_probabilities,
    )
    predictions = [
        _mark_rerun_prediction(prediction, "blast_rerun")
        for prediction in predictions
        if _useful_blast_prediction(prediction, profile)
    ]
    evidence = [_blast_evidence(row) for row in useful_rows[:3]]
    status = "succeeded" if predictions else "skipped"
    summary = (
        f"BLAST rerun added {len(predictions)} relaxed EC/GO-linked prediction(s)."
        if predictions
        else "BLAST rerun completed, but no EC/GO-bearing hit met relaxed evidence thresholds."
    )
    action = FollowUpAction(
        action_type="blast_rerun",
        status=status,
        trigger=trigger,
        input_source=str(query_fasta),
        evidence_added=bool(predictions),
        summary=summary,
        next_tool_if_unresolved="If still REVIEW, expand homology search to TrEMBL/UniPARC/MGNify or run profile-HMM/domain tools.",
        command_summary=command_summary,
        exit_code=0,
        runtime_seconds=run["runtime_seconds"] + annotate["runtime_seconds"],
        output_files=[str(path) for path in (query_fasta, raw_path, annotated_path, metadata_path) if path.exists() or path == metadata_path],
        new_hits_count=len(predictions),
        top_hit_summary=evidence[0].summary if evidence else "",
        rerun_profile=profile["name"],
        rerun_profile_reason=profile["reason"],
        rerun_parameters=_public_blast_parameters(profile),
        llm_feedback_used=profile["feedback_used"],
    )
    _write_metadata(metadata_path, action=action, stderr=run["stderr"], stdout=run["stdout"])
    _store_tool_cache(
        cache_dir,
        [query_fasta, raw_path, annotated_path, metadata_path],
    )
    return LocalToolResult(action, evidence, predictions)


def run_trembl_blast_rerun(
    *,
    packet: ProteinPacket,
    mapping_file: Path | None,
    output_dir: Path,
    ref_dir: Path,
    min_probabilities: Mapping[str, float] | None = None,
    rerun_plan: Mapping[str, Any] | None = None,
) -> LocalToolResult:
    trigger = (
        "REVIEW result still lacks enough curated sequence-homology evidence; "
        "expanding BLAST to TrEMBL with accession-to-GO/EC/Rhea maps."
    )
    profile = _blast_profile_from_plan(rerun_plan)
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = output_dir / "trembl_blast_rerun_metadata.json"

    ok, message = check_trembl_capability()
    if not ok:
        action = FollowUpAction(
            action_type="trembl_blast_rerun",
            status="unavailable",
            trigger=trigger,
            summary=message,
            next_tool_if_unresolved=(
                "Provide a TrEMBL BLAST database plus trembl_go_dict.json, "
                "trembl_ec_dict.json, and trembl_rhea_dict.json."
            ),
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=message)
        return LocalToolResult(action, [], [])

    query_record = _query_record(packet, mapping_file)
    if not query_record:
        action = FollowUpAction(
            action_type="trembl_blast_rerun",
            status="unavailable",
            trigger=trigger,
            summary="Query sequence was unavailable, so TrEMBL BLAST could not be re-run.",
            next_tool_if_unresolved="Provide protein_ID_map.json or FASTA sequence input for rerun.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=action.summary)
        return LocalToolResult(action, [], [])

    query_fasta = output_dir / "query.fasta"
    raw_path = output_dir / "trembl_blast_rerun_raw.tsv"
    annotated_path = output_dir / "trembl_blast_rerun_annotated.tsv"
    _write_query_fasta(query_fasta, query_record, packet)

    cache_dir = _tool_cache_dir("trembl_blast", _trembl_blast_cache_key(query_record, profile))
    cached = _load_cached_trembl_blast_result(
        cache_dir=cache_dir,
        output_dir=output_dir,
        packet=packet,
        mapping_file=mapping_file,
        ref_dir=ref_dir,
        min_probabilities=min_probabilities,
        rerun_profile=profile,
    )
    if cached is not None:
        return cached

    command = [
        config.BLASTP_BIN,
        "-query",
        str(query_fasta),
        "-out",
        str(raw_path),
        "-db",
        str(config.TREMBL_BLAST_DB_PATH),
        "-evalue",
        str(profile["evalue"]),
        "-word_size",
        "3",
        "-matrix",
        "BLOSUM62",
        "-max_target_seqs",
        str(profile["max_targets"]),
        "-qcov_hsp_perc",
        str(profile["min_qcov"]),
        "-outfmt",
        "6 qseqid sseqid pident length qstart qend sstart send qcovs qcovhsp evalue bitscore",
        "-num_threads",
        "2",
    ]
    run = _run_command(command, timeout_seconds=config.BLAST_RERUN_TIMEOUT_SECONDS)
    output_files = [str(path) for path in (query_fasta, raw_path, annotated_path, metadata_path)]
    command_summary = _command_summary(command)
    if run["exit_code"] != 0:
        action = FollowUpAction(
            action_type="trembl_blast_rerun",
            status="failed",
            trigger=trigger,
            input_source=str(query_fasta),
            summary=_stderr_summary("TrEMBL BLAST rerun failed", run),
            next_tool_if_unresolved="Inspect the TrEMBL BLAST command/database and rerun the job.",
            command_summary=command_summary,
            exit_code=run["exit_code"],
            runtime_seconds=run["runtime_seconds"],
            output_files=output_files,
        )
        _write_metadata(metadata_path, action=action, stderr=run["stderr"], stdout=run["stdout"])
        return LocalToolResult(action, [], [])

    if not raw_path.exists() or raw_path.stat().st_size == 0:
        action = FollowUpAction(
            action_type="trembl_blast_rerun",
            status="skipped",
            trigger=trigger,
            input_source=str(query_fasta),
            summary="TrEMBL BLAST rerun completed but returned no hits.",
            next_tool_if_unresolved="Try UniPARC/MGnify, lower recall thresholds, or profile-HMM/domain tools.",
            command_summary=command_summary,
            exit_code=run["exit_code"],
            runtime_seconds=run["runtime_seconds"],
            output_files=output_files,
            new_hits_count=0,
        )
        _write_metadata(metadata_path, action=action, stderr=run["stderr"], stdout=run["stdout"])
        return LocalToolResult(action, [], [])

    try:
        _annotate_blast_raw(
            raw_path,
            annotated_path,
            config.TREMBL_REF_DIR,
            map_prefix="trembl",
        )
    except Exception as exc:  # noqa: BLE001
        action = FollowUpAction(
            action_type="trembl_blast_rerun",
            status="failed",
            trigger=trigger,
            input_source=str(raw_path),
            summary=f"TrEMBL BLAST annotation failed: {exc}",
            next_tool_if_unresolved="Verify TrEMBL accession-to-GO/EC/Rhea mapping JSON files.",
            command_summary=command_summary,
            exit_code=0,
            runtime_seconds=run["runtime_seconds"],
            output_files=output_files,
        )
        _write_metadata(metadata_path, action=action, stderr=str(exc), stdout=run["stdout"])
        return LocalToolResult(action, [], [])

    rows = _read_tsv_dicts(annotated_path)
    useful_rows = [row for row in rows if _useful_blast_row(row, profile)]
    predictions = _normalized_predictions(
        tool="blast",
        annotated_path=annotated_path,
        mapping_file=mapping_file,
        ref_dir=ref_dir,
        protein_id=packet.protein_id,
        min_probabilities=min_probabilities,
    )
    predictions = [
        _mark_rerun_prediction({**prediction, "tool": "trembl_blast"}, "trembl_blast_rerun")
        for prediction in predictions
        if _useful_blast_prediction(prediction, profile)
    ]
    evidence = [_blast_evidence(row, source_label="TrEMBL BLAST rerun") for row in useful_rows[:3]]
    status = "succeeded" if predictions else "skipped"
    summary = (
        f"TrEMBL BLAST rerun added {len(predictions)} EC/GO/Rhea-linked prediction(s)."
        if predictions
        else "TrEMBL BLAST returned hits, but none had mapped EC/GO/Rhea evidence above relaxed thresholds."
    )
    action = FollowUpAction(
        action_type="trembl_blast_rerun",
        status=status,
        trigger=trigger,
        input_source=str(query_fasta),
        evidence_added=bool(predictions),
        summary=summary,
        next_tool_if_unresolved=(
            "If still REVIEW, move to UniPARC/MGnify or profile-HMM/domain tools; "
            "TrEMBL is unreviewed and should not seal by itself."
        ),
        command_summary=command_summary,
        exit_code=0,
        runtime_seconds=run["runtime_seconds"],
        output_files=[str(path) for path in (query_fasta, raw_path, annotated_path, metadata_path) if path.exists() or path == metadata_path],
        new_hits_count=len(predictions),
        top_hit_summary=evidence[0].summary if evidence else "",
        rerun_profile=profile["name"],
        rerun_profile_reason=profile["reason"],
        rerun_parameters=_public_blast_parameters(profile),
        llm_feedback_used=profile["feedback_used"],
    )
    _write_metadata(metadata_path, action=action, stderr=run["stderr"], stdout=run["stdout"])
    _store_tool_cache(cache_dir, [query_fasta, raw_path, annotated_path, metadata_path])
    return LocalToolResult(action, evidence, predictions)


def run_foldseek_rerun(
    *,
    packet: ProteinPacket,
    mapping_file: Path | None,
    output_dir: Path,
    ref_dir: Path,
    manifest: Mapping[str, Any],
    min_probabilities: Mapping[str, float] | None = None,
    rerun_plan: Mapping[str, Any] | None = None,
) -> LocalToolResult:
    trigger = "REVIEW result still lacks enough structure evidence after existing-output checks."
    profile = _foldseek_profile_from_plan(rerun_plan)
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = output_dir / "foldseek_rerun_metadata.json"

    ok, message = check_foldseek_capability()
    if not ok:
        action = FollowUpAction(
            action_type="foldseek_rerun",
            status="unavailable",
            trigger=trigger,
            summary=message,
            next_tool_if_unresolved="Install foldseek and provide a curated Foldseek database.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=message)
        return LocalToolResult(action, [], [])

    query_pdb_source = _find_query_pdb(packet, mapping_file, manifest)
    if not query_pdb_source:
        action = FollowUpAction(
            action_type="foldseek_rerun",
            status="unavailable",
            trigger=trigger,
            summary="Query PDB was unavailable, so Foldseek could not be re-run.",
            next_tool_if_unresolved="Run Boltz/ESMFold/ColabFold or upload a PDB, then run Foldseek.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=action.summary)
        return LocalToolResult(action, [], [])

    query_pdb = output_dir / f"{_query_internal_id(packet, mapping_file)}.pdb"
    raw_path = output_dir / "foldseek_rerun_raw.tsv"
    output_prefix = output_dir / "foldseek_rerun"
    unfiltered_path = output_dir / "foldseek_rerun_unfiltered.tsv"
    filtered_path = output_dir / "foldseek_rerun_filtered.tsv"
    tmp_dir = output_dir / "foldseek_tmp"
    shutil.copyfile(query_pdb_source, query_pdb)
    cache_dir = _tool_cache_dir("foldseek", _foldseek_cache_key(query_pdb_source, profile))
    cached = _load_cached_foldseek_result(
        cache_dir=cache_dir,
        output_dir=output_dir,
        packet=packet,
        mapping_file=mapping_file,
        ref_dir=ref_dir,
        min_probabilities=min_probabilities,
        rerun_profile=profile,
    )
    if cached is not None:
        return cached

    command = [
        config.FOLDSEEK_BIN,
        "easy-search",
        str(query_pdb),
        str(config.FOLDSEEK_DB_PATH),
        str(raw_path),
        str(tmp_dir),
        "--max-seqs",
        str(profile["max_targets"]),
        "--format-mode",
        "4",
        "--format-output",
        "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,rmsd,prob,qtmscore,ttmscore,qcov,tcov,qlen,tlen,theader",
    ]
    run = _run_command(command, timeout_seconds=config.FOLDSEEK_RERUN_TIMEOUT_SECONDS)
    output_files = [
        str(query_pdb),
        str(raw_path),
        str(unfiltered_path),
        str(filtered_path),
        str(metadata_path),
    ]
    command_summary = _command_summary(command)
    if run["exit_code"] != 0:
        action = FollowUpAction(
            action_type="foldseek_rerun",
            status="failed",
            trigger=trigger,
            input_source=str(query_pdb),
            summary=_stderr_summary("Foldseek rerun failed", run),
            next_tool_if_unresolved="Inspect the Foldseek command/database/PDB and rerun the job.",
            command_summary=command_summary,
            exit_code=run["exit_code"],
            runtime_seconds=run["runtime_seconds"],
            output_files=output_files,
        )
        _write_metadata(metadata_path, action=action, stderr=run["stderr"], stdout=run["stdout"])
        return LocalToolResult(action, [], [])

    if not raw_path.exists() or raw_path.stat().st_size == 0:
        action = FollowUpAction(
            action_type="foldseek_rerun",
            status="skipped",
            trigger=trigger,
            input_source=str(query_pdb),
            summary="Foldseek rerun completed but returned no hits.",
            next_tool_if_unresolved="Try a broader structural database or improve the query structure.",
            command_summary=command_summary,
            exit_code=run["exit_code"],
            runtime_seconds=run["runtime_seconds"],
            output_files=output_files,
            new_hits_count=0,
        )
        _write_metadata(metadata_path, action=action, stderr=run["stderr"], stdout=run["stdout"])
        return LocalToolResult(action, [], [])

    annotate = _run_command(
        [
            sys.executable,
            str(config.REPO_ROOT / "bin" / "uniprot2function_foldseek.py"),
            "-i",
            str(raw_path),
            "-o",
            str(output_prefix),
            "-r",
            str(ref_dir),
            "--min_bit_score",
            str(profile["min_bits"]),
            "--min_qtmscore",
            str(profile["min_qtmscore"]),
            "--min_ttmscore",
            str(profile["min_ttmscore"]),
        ],
        timeout_seconds=60,
    )
    if annotate["exit_code"] != 0:
        try:
            _annotate_foldseek_raw(raw_path, output_prefix, ref_dir)
            annotate = {
                **annotate,
                "exit_code": 0,
                "stdout": annotate["stdout"] + "\nUsed built-in fallback Foldseek annotator.",
            }
        except Exception as exc:  # noqa: BLE001
            action = FollowUpAction(
                action_type="foldseek_rerun",
                status="failed",
                trigger=trigger,
                input_source=str(raw_path),
                summary=f"{_stderr_summary('Foldseek annotation failed', annotate)}; fallback failed: {exc}",
                next_tool_if_unresolved="Verify reference_files mappings and rerun Foldseek annotation.",
                command_summary=command_summary,
                exit_code=annotate["exit_code"],
                runtime_seconds=run["runtime_seconds"] + annotate["runtime_seconds"],
                output_files=output_files,
            )
            _write_metadata(
                metadata_path,
                action=action,
                stderr=run["stderr"] + "\n" + annotate["stderr"],
                stdout=run["stdout"] + "\n" + annotate["stdout"],
            )
            return LocalToolResult(action, [], [])

    rows = _read_tsv_dicts(filtered_path)
    useful_rows = [row for row in rows if _useful_foldseek_row(row, profile)]
    predictions = _normalized_predictions(
        tool="foldseek",
        annotated_path=filtered_path,
        mapping_file=mapping_file,
        ref_dir=ref_dir,
        protein_id=packet.protein_id,
        min_probabilities=min_probabilities,
    )
    predictions = [
        _mark_rerun_prediction(prediction, "foldseek_rerun")
        for prediction in predictions
        if _useful_foldseek_prediction(prediction, profile)
    ]
    evidence = [_foldseek_evidence(row) for row in useful_rows[:3]]
    status = "succeeded" if predictions else "skipped"
    summary = (
        f"Foldseek rerun added {len(predictions)} relaxed EC/GO-linked prediction(s)."
        if predictions
        else "Foldseek rerun completed, but no EC/GO-bearing structural hit met relaxed thresholds."
    )
    action = FollowUpAction(
        action_type="foldseek_rerun",
        status=status,
        trigger=trigger,
        input_source=str(query_pdb),
        evidence_added=bool(predictions),
        summary=summary,
        next_tool_if_unresolved="If still REVIEW, run active-site/substrate comparison or improve the predicted structure.",
        command_summary=command_summary,
        exit_code=0,
        runtime_seconds=run["runtime_seconds"] + annotate["runtime_seconds"],
        output_files=[str(path) for path in (query_pdb, raw_path, unfiltered_path, filtered_path, metadata_path) if path.exists() or path == metadata_path],
        new_hits_count=len(predictions),
        top_hit_summary=evidence[0].summary if evidence else "",
        rerun_profile=profile["name"],
        rerun_profile_reason=profile["reason"],
        rerun_parameters=_public_foldseek_parameters(profile),
        llm_feedback_used=profile["feedback_used"],
    )
    _write_metadata(metadata_path, action=action, stderr=run["stderr"], stdout=run["stdout"])
    _store_tool_cache(
        cache_dir,
        [query_pdb, raw_path, unfiltered_path, filtered_path, metadata_path],
    )
    return LocalToolResult(action, evidence, predictions)


def run_diamond_rerun(
    *,
    packet: ProteinPacket,
    mapping_file: Path | None,
    output_dir: Path,
    ref_dir: Path,
    min_probabilities: Mapping[str, float] | None = None,
    rerun_plan: Mapping[str, Any] | None = None,
) -> LocalToolResult:
    trigger = "REVIEW result needs higher-recall sequence homology evidence from local DIAMOND."
    profile = _blast_profile_from_plan(rerun_plan)
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = output_dir / "diamond_rerun_metadata.json"

    ok, message = check_diamond_capability()
    if not ok:
        action = FollowUpAction(
            action_type="diamond_rerun",
            status="unavailable",
            trigger=trigger,
            summary=message,
            next_tool_if_unresolved="Install DIAMOND and configure DIAMOND_DB_PATH.",
            output_files=[str(metadata_path)],
            rerun_profile=profile["name"],
            rerun_profile_reason=profile["reason"],
            rerun_parameters=_public_blast_parameters(profile),
            llm_feedback_used=profile["feedback_used"],
        )
        _write_metadata(metadata_path, action=action, stderr=message)
        return LocalToolResult(action, [], [])

    query_record = _query_record(packet, mapping_file)
    if not query_record:
        action = FollowUpAction(
            action_type="diamond_rerun",
            status="unavailable",
            trigger=trigger,
            summary="Query sequence was unavailable, so DIAMOND could not be re-run.",
            next_tool_if_unresolved="Provide protein_ID_map.json or FASTA sequence input for rerun.",
            output_files=[str(metadata_path)],
            rerun_profile=profile["name"],
            rerun_profile_reason=profile["reason"],
            rerun_parameters=_public_blast_parameters(profile),
            llm_feedback_used=profile["feedback_used"],
        )
        _write_metadata(metadata_path, action=action, stderr=action.summary)
        return LocalToolResult(action, [], [])

    query_fasta = output_dir / "query.fasta"
    raw_path = output_dir / "diamond_rerun_raw.tsv"
    annotated_path = output_dir / "diamond_rerun_annotated.tsv"
    _write_query_fasta(query_fasta, query_record, packet)

    command = [
        config.DIAMOND_BIN,
        "blastp",
        "--query",
        str(query_fasta),
        "--db",
        str(config.DIAMOND_DB_PATH),
        "--out",
        str(raw_path),
        "--evalue",
        str(profile["evalue"]),
        "--max-target-seqs",
        str(profile["max_targets"]),
        "--outfmt",
        "6",
        "qseqid",
        "sseqid",
        "pident",
        "length",
        "qstart",
        "qend",
        "sstart",
        "send",
        "qcovhsp",
        "qcovhsp",
        "evalue",
        "bitscore",
        "--threads",
        "2",
    ]
    run = _run_command(command, timeout_seconds=config.DIAMOND_RERUN_TIMEOUT_SECONDS)
    output_files = [str(path) for path in (query_fasta, raw_path, annotated_path, metadata_path)]
    command_summary = _command_summary(command)
    if run["exit_code"] != 0:
        action = FollowUpAction(
            action_type="diamond_rerun",
            status="failed",
            trigger=trigger,
            input_source=str(query_fasta),
            summary=_stderr_summary("DIAMOND rerun failed", run),
            next_tool_if_unresolved="Inspect DIAMOND command/database and rerun the job.",
            command_summary=command_summary,
            exit_code=run["exit_code"],
            runtime_seconds=run["runtime_seconds"],
            output_files=output_files,
            rerun_profile=profile["name"],
            rerun_profile_reason=profile["reason"],
            rerun_parameters=_public_blast_parameters(profile),
            llm_feedback_used=profile["feedback_used"],
        )
        _write_metadata(metadata_path, action=action, stderr=run["stderr"], stdout=run["stdout"])
        return LocalToolResult(action, [], [])

    if not raw_path.exists() or raw_path.stat().st_size == 0:
        action = FollowUpAction(
            action_type="diamond_rerun",
            status="skipped",
            trigger=trigger,
            input_source=str(query_fasta),
            summary="DIAMOND rerun completed but returned no hits.",
            next_tool_if_unresolved="Try a broader database, HMMER/Pfam, KofamScan, or remote homology search.",
            command_summary=command_summary,
            exit_code=run["exit_code"],
            runtime_seconds=run["runtime_seconds"],
            output_files=output_files,
            rerun_profile=profile["name"],
            rerun_profile_reason=profile["reason"],
            rerun_parameters=_public_blast_parameters(profile),
            llm_feedback_used=profile["feedback_used"],
        )
        _write_metadata(metadata_path, action=action, stderr=run["stderr"], stdout=run["stdout"])
        return LocalToolResult(action, [], [])

    try:
        _annotate_blast_raw(raw_path, annotated_path, ref_dir)
    except Exception as exc:  # noqa: BLE001
        action = FollowUpAction(
            action_type="diamond_rerun",
            status="failed",
            trigger=trigger,
            input_source=str(raw_path),
            summary=f"DIAMOND annotation failed: {exc}",
            next_tool_if_unresolved="Verify reference_files mappings for the DIAMOND database.",
            command_summary=command_summary,
            exit_code=0,
            runtime_seconds=run["runtime_seconds"],
            output_files=output_files,
            rerun_profile=profile["name"],
            rerun_profile_reason=profile["reason"],
            rerun_parameters=_public_blast_parameters(profile),
            llm_feedback_used=profile["feedback_used"],
        )
        _write_metadata(metadata_path, action=action, stderr=str(exc), stdout=run["stdout"])
        return LocalToolResult(action, [], [])

    rows = _read_tsv_dicts(annotated_path)
    useful_rows = [row for row in rows if _useful_blast_row(row, profile)]
    predictions = _normalized_predictions(
        tool="blast",
        annotated_path=annotated_path,
        mapping_file=mapping_file,
        ref_dir=ref_dir,
        protein_id=packet.protein_id,
        min_probabilities=min_probabilities,
    )
    predictions = [
        _mark_rerun_prediction({**prediction, "tool": "diamond"}, "diamond_rerun")
        for prediction in predictions
        if _useful_blast_prediction(prediction, profile)
    ]
    evidence = [_blast_evidence(row, source_label="DIAMOND rerun") for row in useful_rows[:3]]
    action = FollowUpAction(
        action_type="diamond_rerun",
        status="succeeded" if predictions else "skipped",
        trigger=trigger,
        input_source=str(query_fasta),
        evidence_added=bool(predictions),
        summary=(
            f"DIAMOND rerun added {len(predictions)} EC/GO-linked high-recall homology prediction(s)."
            if predictions
            else "DIAMOND returned hits, but none had EC/GO evidence above the selected profile thresholds."
        ),
        next_tool_if_unresolved="If still REVIEW, try KofamScan/Pfam/domain tools or broader non-curated databases.",
        command_summary=command_summary,
        exit_code=0,
        runtime_seconds=run["runtime_seconds"],
        output_files=[str(path) for path in (query_fasta, raw_path, annotated_path, metadata_path) if path.exists() or path == metadata_path],
        new_hits_count=len(predictions),
        top_hit_summary=evidence[0].summary if evidence else "",
        rerun_profile=profile["name"],
        rerun_profile_reason=profile["reason"],
        rerun_parameters=_public_blast_parameters(profile),
        llm_feedback_used=profile["feedback_used"],
    )
    _write_metadata(metadata_path, action=action, stderr=run["stderr"], stdout=run["stdout"])
    return LocalToolResult(action, evidence, predictions)


def run_kofamscan_scan(
    *,
    packet: ProteinPacket,
    mapping_file: Path | None,
    output_dir: Path,
) -> LocalToolResult:
    trigger = "REVIEW result needs orthology/enzyme-family support from local KofamScan."
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = output_dir / "kofamscan_metadata.json"
    ok, message = check_kofamscan_capability()
    if not ok:
        action = FollowUpAction(
            action_type="kofamscan_scan",
            status="unavailable",
            trigger=trigger,
            summary=message,
            next_tool_if_unresolved="Install KofamScan and configure KOFAM_PROFILE_DIR plus KOFAM_KO_LIST_PATH.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=message)
        return LocalToolResult(action, [], [])

    query_record = _query_record(packet, mapping_file)
    if not query_record:
        action = FollowUpAction(
            action_type="kofamscan_scan",
            status="unavailable",
            trigger=trigger,
            summary="Query sequence was unavailable, so KofamScan could not be run.",
            next_tool_if_unresolved="Provide protein_ID_map.json or FASTA sequence input.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=action.summary)
        return LocalToolResult(action, [], [])

    query_fasta = output_dir / "query.fasta"
    tsv_path = output_dir / "kofamscan.tsv"
    _write_query_fasta(query_fasta, query_record, packet)
    command = [
        config.KOFAMSCAN_BIN,
        "-o",
        str(tsv_path),
        "-f",
        "mapper",
        "-p",
        str(config.KOFAM_PROFILE_DIR),
        "-k",
        str(config.KOFAM_KO_LIST_PATH),
        str(query_fasta),
    ]
    run = _run_command(command, timeout_seconds=config.KOFAMSCAN_TIMEOUT_SECONDS)
    command_summary = _command_summary(command)
    output_files = [str(query_fasta), str(tsv_path), str(metadata_path)]
    if run["exit_code"] != 0:
        action = FollowUpAction(
            action_type="kofamscan_scan",
            status="failed",
            trigger=trigger,
            input_source=str(query_fasta),
            summary=_stderr_summary("KofamScan failed", run),
            next_tool_if_unresolved="Inspect KofamScan profiles/KO list or run eggNOG/KEGG-family tools.",
            command_summary=command_summary,
            exit_code=run["exit_code"],
            runtime_seconds=run["runtime_seconds"],
            output_files=output_files,
        )
        _write_metadata(metadata_path, action=action, stdout=run["stdout"], stderr=run["stderr"])
        return LocalToolResult(action, [], [])

    predictions, evidence = _parse_kofamscan_output(tsv_path, packet)
    action = FollowUpAction(
        action_type="kofamscan_scan",
        status="succeeded" if predictions else "skipped",
        trigger=trigger,
        input_source=str(query_fasta),
        evidence_added=bool(predictions),
        summary=(
            f"KofamScan added {len(predictions)} KO/enzyme-family signal(s)."
            if predictions
            else "KofamScan completed but no KO hit was detected."
        ),
        next_tool_if_unresolved="If still REVIEW, use curated homology or reaction-level tools before sealing.",
        command_summary=command_summary,
        exit_code=0,
        runtime_seconds=run["runtime_seconds"],
        output_files=[path for path in output_files if Path(path).exists() or path == str(metadata_path)],
        new_hits_count=len(predictions),
        top_hit_summary=evidence[0].summary if evidence else "",
    )
    _write_metadata(metadata_path, action=action, stdout=run["stdout"], stderr=run["stderr"])
    return LocalToolResult(action, evidence, predictions)


def run_folddisco_rerun(
    *,
    packet: ProteinPacket,
    mapping_file: Path | None,
    output_dir: Path,
    manifest: Mapping[str, Any],
) -> LocalToolResult:
    trigger = "REVIEW result needs local structural motif or active-site support from Folddisco."
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = output_dir / "folddisco_metadata.json"
    ok, message = check_folddisco_capability()
    if not ok:
        action = FollowUpAction(
            action_type="folddisco_rerun",
            status="unavailable",
            trigger=trigger,
            summary=message,
            next_tool_if_unresolved="Install Folddisco and configure FOLDDISCO_INDEX_PATH.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=message)
        return LocalToolResult(action, [], [])

    query_pdb_source = _find_query_pdb(packet, mapping_file, manifest)
    if not query_pdb_source:
        action = FollowUpAction(
            action_type="folddisco_rerun",
            status="unavailable",
            trigger=trigger,
            summary="Query PDB was unavailable, so Folddisco could not be run.",
            next_tool_if_unresolved="Run Boltz/ESMFold/ColabFold or upload a PDB, then run Folddisco.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=action.summary)
        return LocalToolResult(action, [], [])

    query_pdb = output_dir / f"{_query_internal_id(packet, mapping_file)}.pdb"
    output_path = output_dir / "folddisco_hits.tsv"
    query_spec = _folddisco_query_spec(query_pdb_source)
    if not query_spec:
        action = FollowUpAction(
            action_type="folddisco_rerun",
            status="unavailable",
            trigger=trigger,
            input_source=str(query_pdb_source),
            summary="Query PDB did not contain enough residues for a Folddisco motif query.",
            next_tool_if_unresolved="Provide a complete PDB structure or run Foldseek/TM-align instead.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=action.summary)
        return LocalToolResult(action, [], [])

    shutil.copyfile(query_pdb_source, query_pdb)
    command = [
        config.FOLDDISCO_BIN,
        "query",
        "-p",
        str(query_pdb),
        "-q",
        query_spec,
        "-i",
        str(config.FOLDDISCO_INDEX_PATH),
        "-o",
        str(output_path),
        "--per-structure",
        "--header",
        "--format-output",
        "tid,idf,min_rmsd,matching_residues",
        "--serial-index",
        "--top",
        str(config.FOLDDISCO_TOP_N),
    ]
    run = _run_command(command, timeout_seconds=config.FOLDDISCO_TIMEOUT_SECONDS)
    command_summary = _command_summary(command)
    output_files = [str(query_pdb), str(output_path), str(metadata_path)]
    if run["exit_code"] != 0:
        action = FollowUpAction(
            action_type="folddisco_rerun",
            status="failed",
            trigger=trigger,
            input_source=str(query_pdb),
            summary=_stderr_summary("Folddisco failed", run),
            next_tool_if_unresolved="Inspect Folddisco command/index or use Foldseek/TM-align plus active-site motif checks.",
            command_summary=command_summary,
            exit_code=run["exit_code"],
            runtime_seconds=run["runtime_seconds"],
            output_files=output_files,
        )
        _write_metadata(metadata_path, action=action, stdout=run["stdout"], stderr=run["stderr"])
        return LocalToolResult(action, [], [])

    predictions, evidence = _parse_folddisco_hits(
        output_path,
        packet,
        query_id=_query_internal_id(packet, mapping_file),
    )
    action = FollowUpAction(
        action_type="folddisco_rerun",
        status="succeeded" if predictions else "skipped",
        trigger=trigger,
        input_source=str(query_pdb),
        evidence_added=bool(predictions),
        summary=(
            f"Folddisco added {len(predictions)} structural motif hit(s)."
            if predictions
            else "Folddisco completed but no structural motif hit was detected."
        ),
        next_tool_if_unresolved="If still REVIEW, inspect catalytic residues or run curated active-site template comparison.",
        command_summary=command_summary,
        exit_code=0,
        runtime_seconds=run["runtime_seconds"],
        output_files=[path for path in output_files if Path(path).exists() or path == str(metadata_path)],
        new_hits_count=len(predictions),
        top_hit_summary=evidence[0].summary if evidence else "",
        rerun_parameters={"query": query_spec, "top": config.FOLDDISCO_TOP_N},
    )
    _write_metadata(metadata_path, action=action, stdout=run["stdout"], stderr=run["stderr"])
    return LocalToolResult(action, evidence, predictions)


def run_interproscan_scan(
    *,
    packet: ProteinPacket,
    mapping_file: Path | None,
    output_dir: Path,
) -> LocalToolResult:
    trigger = "REVIEW result needs real domain/family and active-site context from a local domain scan."
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = output_dir / "interproscan_metadata.json"
    ok, message = check_interproscan_capability()
    if not ok:
        action = FollowUpAction(
            action_type="interproscan_scan",
            status="unavailable",
            trigger=trigger,
            summary=message,
            next_tool_if_unresolved="Install InterProScan or provide existing Pfam/InterPro/PROSITE outputs.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=message)
        return LocalToolResult(action, [], [])

    query_record = _query_record(packet, mapping_file)
    if not query_record:
        action = FollowUpAction(
            action_type="interproscan_scan",
            status="unavailable",
            trigger=trigger,
            summary="Query sequence was unavailable, so InterProScan could not be run.",
            next_tool_if_unresolved="Provide protein_ID_map.json or FASTA sequence input for domain scanning.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=action.summary)
        return LocalToolResult(action, [], [])

    query_fasta = output_dir / "query.fasta"
    tsv_path = output_dir / "interproscan.tsv"
    _write_query_fasta(query_fasta, query_record, packet)
    command = [
        config.INTERPROSCAN_BIN,
        "-i",
        str(query_fasta),
        "-f",
        "TSV",
        "-dp",
        "-goterms",
        "-pa",
        "-o",
        str(tsv_path),
    ]
    run = _run_command(command, timeout_seconds=config.INTERPROSCAN_TIMEOUT_SECONDS)
    command_summary = _command_summary(command)
    output_files = [str(query_fasta), str(tsv_path), str(metadata_path)]
    if run["exit_code"] != 0:
        action = FollowUpAction(
            action_type="interproscan_scan",
            status="failed",
            trigger=trigger,
            input_source=str(query_fasta),
            summary=_stderr_summary("InterProScan failed", run),
            next_tool_if_unresolved="Inspect InterProScan installation/data files or use Pfam/PROSITE fallback scans.",
            command_summary=command_summary,
            exit_code=run["exit_code"],
            runtime_seconds=run["runtime_seconds"],
            output_files=output_files,
        )
        _write_metadata(metadata_path, action=action, stdout=run["stdout"], stderr=run["stderr"])
        return LocalToolResult(action, [], [])

    predictions, evidence = _parse_interproscan_tsv(tsv_path, packet)
    action = FollowUpAction(
        action_type="interproscan_scan",
        status="succeeded" if predictions else "skipped",
        trigger=trigger,
        input_source=str(query_fasta),
        evidence_added=bool(predictions),
        summary=(
            f"InterProScan added {len(predictions)} domain/signature signal(s)."
            if predictions
            else "InterProScan completed but no domain or motif signal was detected."
        ),
        next_tool_if_unresolved="If still REVIEW, check active-site residue conservation and substrate/cofactor compatibility.",
        command_summary=command_summary,
        exit_code=0,
        runtime_seconds=run["runtime_seconds"],
        output_files=[path for path in output_files if Path(path).exists() or path == str(metadata_path)],
        new_hits_count=len(predictions),
        top_hit_summary=evidence[0].summary if evidence else "",
    )
    _write_metadata(metadata_path, action=action, stdout=run["stdout"], stderr=run["stderr"])
    return LocalToolResult(action, evidence, predictions)


def run_pfam_hmm_scan(
    *,
    packet: ProteinPacket,
    mapping_file: Path | None,
    output_dir: Path,
) -> LocalToolResult:
    trigger = "REVIEW result needs Pfam family/domain support from local hmmsearch."
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = output_dir / "pfam_hmm_metadata.json"
    ok, message = check_pfam_capability()
    if not ok:
        action = FollowUpAction(
            action_type="pfam_hmm_scan",
            status="unavailable",
            trigger=trigger,
            summary=message,
            next_tool_if_unresolved="Install HMMER and configure PFAM_HMM_PATH, or run InterProScan.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=message)
        return LocalToolResult(action, [], [])

    query_record = _query_record(packet, mapping_file)
    if not query_record:
        action = FollowUpAction(
            action_type="pfam_hmm_scan",
            status="unavailable",
            trigger=trigger,
            summary="Query sequence was unavailable, so Pfam HMM scan could not be run.",
            next_tool_if_unresolved="Provide protein_ID_map.json or FASTA sequence input for Pfam scanning.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=action.summary)
        return LocalToolResult(action, [], [])

    query_fasta = output_dir / "query.fasta"
    tblout_path = output_dir / "pfam_hmm.tblout"
    _write_query_fasta(query_fasta, query_record, packet)
    command = [
        config.HMMSEARCH_BIN,
        "--tblout",
        str(tblout_path),
        "--noali",
        str(config.PFAM_HMM_PATH),
        str(query_fasta),
    ]
    run = _run_command(command, timeout_seconds=config.PFAM_SCAN_TIMEOUT_SECONDS)
    command_summary = _command_summary(command)
    output_files = [str(query_fasta), str(tblout_path), str(metadata_path)]
    if run["exit_code"] != 0:
        action = FollowUpAction(
            action_type="pfam_hmm_scan",
            status="failed",
            trigger=trigger,
            input_source=str(query_fasta),
            summary=_stderr_summary("Pfam hmmsearch failed", run),
            next_tool_if_unresolved="Inspect HMMER/Pfam database configuration or run InterProScan.",
            command_summary=command_summary,
            exit_code=run["exit_code"],
            runtime_seconds=run["runtime_seconds"],
            output_files=output_files,
        )
        _write_metadata(metadata_path, action=action, stdout=run["stdout"], stderr=run["stderr"])
        return LocalToolResult(action, [], [])

    predictions, evidence = _parse_pfam_tblout(tblout_path, packet)
    action = FollowUpAction(
        action_type="pfam_hmm_scan",
        status="succeeded" if predictions else "skipped",
        trigger=trigger,
        input_source=str(query_fasta),
        evidence_added=bool(predictions),
        summary=(
            f"Pfam HMM scan added {len(predictions)} family/domain signal(s)."
            if predictions
            else "Pfam HMM scan completed but no domain signal was detected."
        ),
        next_tool_if_unresolved="If still REVIEW, run active-site motif or substrate/cofactor checks.",
        command_summary=command_summary,
        exit_code=0,
        runtime_seconds=run["runtime_seconds"],
        output_files=[path for path in output_files if Path(path).exists() or path == str(metadata_path)],
        new_hits_count=len(predictions),
        top_hit_summary=evidence[0].summary if evidence else "",
    )
    _write_metadata(metadata_path, action=action, stdout=run["stdout"], stderr=run["stderr"])
    return LocalToolResult(action, evidence, predictions)


def run_prosite_motif_scan(
    *,
    packet: ProteinPacket,
    mapping_file: Path | None,
    output_dir: Path,
) -> LocalToolResult:
    trigger = "REVIEW result needs active-site or conserved motif support from PROSITE-like patterns."
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = output_dir / "prosite_motif_metadata.json"
    ok, message = check_prosite_capability()
    if not ok:
        action = FollowUpAction(
            action_type="prosite_motif_scan",
            status="unavailable",
            trigger=trigger,
            summary=message,
            next_tool_if_unresolved="Configure PROSITE_PATTERNS_PATH or run InterProScan with PROSITE data.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=message)
        return LocalToolResult(action, [], [])

    query_record = _query_record(packet, mapping_file)
    if not query_record:
        action = FollowUpAction(
            action_type="prosite_motif_scan",
            status="unavailable",
            trigger=trigger,
            summary="Query sequence was unavailable, so PROSITE motif scan could not be run.",
            next_tool_if_unresolved="Provide protein_ID_map.json or FASTA sequence input for motif scanning.",
            output_files=[str(metadata_path)],
        )
        _write_metadata(metadata_path, action=action, stderr=action.summary)
        return LocalToolResult(action, [], [])

    hits_path = output_dir / "prosite_motif_hits.tsv"
    start = time.perf_counter()
    predictions, evidence = _scan_prosite_patterns(
        sequence=query_record["sequence"],
        patterns_path=config.PROSITE_PATTERNS_PATH,
        packet=packet,
    )
    _write_tsv_dicts(
        hits_path,
        [
            {
                "protein_id": packet.protein_id,
                "motif_id": item.hit_id,
                "summary": item.summary,
                "metrics": json.dumps(item.metrics, sort_keys=True),
            }
            for item in evidence
        ],
        fieldnames=["protein_id", "motif_id", "summary", "metrics"],
    )
    runtime = round(time.perf_counter() - start, 3)
    action = FollowUpAction(
        action_type="prosite_motif_scan",
        status="succeeded" if predictions else "skipped",
        trigger=trigger,
        input_source=str(config.PROSITE_PATTERNS_PATH),
        evidence_added=bool(predictions),
        summary=(
            f"PROSITE motif scan added {len(predictions)} active-site/motif signal(s)."
            if predictions
            else "PROSITE motif scan completed but no motif signal was detected."
        ),
        next_tool_if_unresolved="If still REVIEW, compare catalytic residues in aligned homologs or use a structure-aware active-site tool.",
        command_summary=f"internal PROSITE pattern scan {config.PROSITE_PATTERNS_PATH}",
        exit_code=0,
        runtime_seconds=runtime,
        output_files=[str(hits_path), str(metadata_path)],
        new_hits_count=len(predictions),
        top_hit_summary=evidence[0].summary if evidence else "",
    )
    _write_metadata(metadata_path, action=action)
    return LocalToolResult(action, evidence, predictions)


def _parse_interproscan_tsv(
    path: Path, packet: ProteinPacket
) -> tuple[list[dict[str, Any]], list[FollowUpEvidence]]:
    if not path.exists():
        return [], []
    predictions: list[dict[str, Any]] = []
    evidence: list[FollowUpEvidence] = []
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) < 11:
            continue
        analysis = fields[3] if len(fields) > 3 else ""
        signature_accession = fields[4] if len(fields) > 4 else ""
        signature_description = fields[5] if len(fields) > 5 else ""
        start = fields[6] if len(fields) > 6 else ""
        end = fields[7] if len(fields) > 7 else ""
        score = fields[8] if len(fields) > 8 else ""
        interpro_id = fields[11] if len(fields) > 11 else ""
        interpro_description = fields[12] if len(fields) > 12 else ""
        go_terms = _split_go_terms(fields[13] if len(fields) > 13 else "")
        if not (signature_accession or interpro_id or go_terms):
            continue
        evidence_type = _domain_evidence_type(
            f"{signature_accession} {interpro_id} {analysis}"
        )
        if analysis.upper() == "PROSITE_PROFILES" or signature_accession.startswith("PS"):
            evidence_type = "prosite"
        summary = _domain_scan_summary(
            source="InterProScan",
            domain_id=interpro_id or signature_accession,
            domain_name=interpro_description or signature_description,
            start=start,
            end=end,
            score=score,
        )
        payload = {
            "source": "InterProScan",
            "domain_id": interpro_id or signature_accession,
            "domain_name": interpro_description or signature_description,
            "evidence_type": evidence_type,
            "active_site_motifs": [signature_accession] if evidence_type == "prosite" else [],
            "catalytic_residue_hints": [],
            "supports_final_call": "partial",
            "evidence_summary": summary,
        }
        predictions.append(
            {
                "tool": "domain_check",
                "pfam_prediction": signature_accession,
                "pfam_description": signature_description,
                "interpro_id": interpro_id,
                "interpro_description": interpro_description,
                "prosite_id": signature_accession if signature_accession.startswith("PS") else "",
                "GO_term": go_terms[0] if go_terms else "",
                "GO_name": "",
                "domain_evidence": payload,
                "active_site_motifs": payload["active_site_motifs"],
                "catalytic_residue_hints": [],
                "followup_source": "interproscan_scan",
            }
        )
        evidence.append(
            FollowUpEvidence(
                source="InterProScan",
                evidence_type="domain_signal",
                candidate_call=packet.candidate_calls[0] if packet.candidate_calls else "",
                evidence_added=True,
                summary=summary,
                metrics={"analysis": analysis, "score": score, "start": start, "end": end},
                hit_id=interpro_id or signature_accession,
                go_terms=go_terms,
            )
        )
    return _dedupe_tool_predictions(predictions), evidence[:5]


def _parse_kofamscan_output(
    path: Path, packet: ProteinPacket
) -> tuple[list[dict[str, Any]], list[FollowUpEvidence]]:
    if not path.exists():
        return [], []
    predictions: list[dict[str, Any]] = []
    evidence: list[FollowUpEvidence] = []
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        clean = line.strip()
        passed = clean.startswith("*")
        fields = clean.lstrip("*").split()
        ko_id = next((field for field in fields if re.match(r"K\d{5}", field)), "")
        if not ko_id:
            continue
        evalue = next((field for field in fields if re.match(r"\d+(\.\d+)?e[-+]\d+", field, re.I)), "")
        score = next((field for field in fields if re.match(r"^\d+(\.\d+)?$", field)), "")
        description = " ".join(fields[fields.index(ko_id) + 1 :]) if ko_id in fields else clean
        ec_terms = re.findall(r"\b\d+\.\d+\.\d+\.\d+\b", description)
        summary = f"KofamScan hit {ko_id}" + (f" ({description})" if description else "")
        if score:
            summary += f" score={score}"
        predictions.append(
            {
                "tool": "kofamscan",
                "protein_id": packet.protein_id,
                "KO_ID": ko_id,
                "description": description,
                "score": score,
                "evalue": evalue,
                "passed_threshold": passed,
                "EC_ID": ec_terms,
                "followup_source": "kofamscan_scan",
            }
        )
        evidence.append(
            FollowUpEvidence(
                source="KofamScan",
                evidence_type="orthology_function",
                candidate_call=ec_terms[0] if ec_terms else ko_id,
                evidence_added=True,
                summary=summary,
                metrics={"score": score, "evalue": evalue, "passed_threshold": passed},
                hit_id=ko_id,
                hit_title=description,
                ec_terms=ec_terms,
            )
        )
    return _dedupe_tool_predictions(predictions[:10]), evidence[:10]


def _parse_folddisco_hits(
    path: Path, packet: ProteinPacket, query_id: str = ""
) -> tuple[list[dict[str, Any]], list[FollowUpEvidence]]:
    if not path.exists():
        return [], []
    go_dict, ec_dict, rhea_dict = _annotation_dicts(config.REFERENCE_DIR, "sprot")
    lines = [line for line in path.read_text().splitlines() if line.strip() and not line.startswith("#")]
    if not lines:
        return [], []
    header = _split_folddisco_row(lines[0])
    has_header = any(name.lower() in {"target", "tid", "pdb", "structure", "id"} for name in header)
    rows: list[dict[str, str]] = []
    if has_header:
        keys = header
        for line in lines[1:]:
            values = _split_folddisco_row(line)
            rows.append({key: values[index] if index < len(values) else "" for index, key in enumerate(keys)})
    else:
        for line in lines:
            values = _split_folddisco_row(line)
            rows.append(
                {
                    "target": values[0] if values else "",
                    "score": values[1] if len(values) > 1 else "",
                    "rmsd": values[2] if len(values) > 2 else "",
                    "matched_residues": values[3] if len(values) > 3 else "",
                }
            )

    predictions: list[dict[str, Any]] = []
    evidence: list[FollowUpEvidence] = []
    for row in rows[:10]:
        target = (
            row.get("target")
            or row.get("tid")
            or row.get("db_key")
            or row.get("pdb")
            or row.get("structure")
            or row.get("id")
            or ""
        )
        accession = _uniprot_from_structure_target(target)
        if query_id and _normalized_id(accession or Path(target).stem) == _normalized_id(query_id):
            continue
        ec_terms = [str(item) for item in ec_dict.get(accession, []) if str(item)]
        go_terms = [str(item) for item in go_dict.get(accession, []) if str(item)]
        rhea_ids = [str(item) for item in rhea_dict.get(accession, []) if str(item)]
        score = row.get("score") or row.get("idf") or row.get("gdt_ts") or row.get("tm_score") or ""
        rmsd = row.get("rmsd") or row.get("min_rmsd") or ""
        matched = row.get("matched_residues") or row.get("matching_residues") or ""
        summary = f"Folddisco motif hit {target or 'unknown target'}"
        if score:
            summary += f" score={score}"
        if rmsd:
            summary += f" rmsd={rmsd}"
        predictions.append(
            {
                "tool": "folddisco",
                "protein_id": packet.protein_id,
                "target": target,
                "uniprot_acc": accession,
                "score": score,
                "rmsd": rmsd,
                "matched_residues": matched,
                "EC_ID": ec_terms,
                "GO_term": go_terms[0] if go_terms else "",
                "Rhea_ID": rhea_ids,
                "description": summary,
                "followup_source": "folddisco_rerun",
            }
        )
        evidence.append(
            FollowUpEvidence(
                source="Folddisco",
                evidence_type="structural_motif",
                candidate_call=ec_terms[0] if ec_terms else "",
                evidence_added=True,
                summary=summary,
                metrics={"score": score, "rmsd": rmsd, "matched_residues": matched},
                hit_id=accession or target,
                hit_title=target,
                ec_terms=ec_terms,
                go_terms=go_terms,
                rhea_ids=rhea_ids,
            )
        )
    return _dedupe_tool_predictions(predictions), evidence


def _split_folddisco_row(line: str) -> list[str]:
    if "\t" in line:
        return [value.strip() for value in line.split("\t")]
    return [value.strip() for value in line.split(",")]


def _parse_pfam_tblout(
    path: Path, packet: ProteinPacket
) -> tuple[list[dict[str, Any]], list[FollowUpEvidence]]:
    if not path.exists():
        return [], []
    predictions: list[dict[str, Any]] = []
    evidence: list[FollowUpEvidence] = []
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) < 6:
            continue
        target_name = fields[0]
        accession = fields[1] if fields[1] != "-" else target_name
        evalue = fields[4] if len(fields) > 4 else ""
        score = fields[5] if len(fields) > 5 else ""
        description = " ".join(fields[18:]) if len(fields) > 18 else target_name
        pfam_id = accession.split(".")[0]
        summary = f"Pfam HMM hit {pfam_id} ({description}) with evalue={evalue}, score={score}"
        payload = {
            "source": "Pfam HMM scan",
            "domain_id": pfam_id,
            "domain_name": description,
            "evidence_type": "pfam",
            "active_site_motifs": [],
            "catalytic_residue_hints": [],
            "supports_final_call": "partial",
            "evidence_summary": summary,
        }
        predictions.append(
            {
                "tool": "domain_check",
                "pfam_prediction": pfam_id,
                "pfam_description": description,
                "domain_evidence": payload,
                "followup_source": "pfam_hmm_scan",
            }
        )
        evidence.append(
            FollowUpEvidence(
                source="Pfam HMM scan",
                evidence_type="domain_signal",
                candidate_call=packet.candidate_calls[0] if packet.candidate_calls else "",
                evidence_added=True,
                summary=summary,
                metrics={"evalue": evalue, "score": score},
                hit_id=pfam_id,
            )
        )
    return _dedupe_tool_predictions(predictions), evidence[:5]


def _scan_prosite_patterns(
    *,
    sequence: str,
    patterns_path: Path,
    packet: ProteinPacket,
) -> tuple[list[dict[str, Any]], list[FollowUpEvidence]]:
    patterns = _load_prosite_patterns(patterns_path)
    sequence = re.sub(r"\s+", "", sequence).upper()
    predictions: list[dict[str, Any]] = []
    evidence: list[FollowUpEvidence] = []
    for pattern in patterns:
        motif_id = str(pattern.get("id") or pattern.get("accession") or "")
        name = str(pattern.get("name") or pattern.get("description") or motif_id)
        raw_pattern = str(pattern.get("pattern") or "")
        regex = _prosite_pattern_to_regex(raw_pattern)
        if not motif_id or not regex:
            continue
        try:
            match = re.search(regex, sequence)
        except re.error:
            continue
        if not match:
            continue
        start = match.start() + 1
        end = match.end()
        summary = f"PROSITE motif {motif_id} ({name}) matched residues {start}-{end}."
        payload = {
            "source": "PROSITE motif scan",
            "domain_id": motif_id,
            "domain_name": name,
            "evidence_type": "active_site_motif",
            "active_site_motifs": [motif_id],
            "catalytic_residue_hints": [f"{motif_id}:{start}-{end}"],
            "supports_final_call": "partial",
            "evidence_summary": summary,
        }
        predictions.append(
            {
                "tool": "domain_check",
                "prosite_id": motif_id,
                "prosite_motif": raw_pattern,
                "pfam_prediction": motif_id,
                "pfam_description": name,
                "domain_evidence": payload,
                "active_site_motifs": [motif_id],
                "catalytic_residue_hints": [f"{motif_id}:{start}-{end}"],
                "followup_source": "prosite_motif_scan",
            }
        )
        evidence.append(
            FollowUpEvidence(
                source="PROSITE motif scan",
                evidence_type="active_site_motif",
                candidate_call=packet.candidate_calls[0] if packet.candidate_calls else "",
                evidence_added=True,
                summary=summary,
                metrics={"start": start, "end": end, "pattern": raw_pattern},
                hit_id=motif_id,
            )
        )
    return predictions, evidence[:5]


def _load_prosite_patterns(path: Path) -> list[dict[str, Any]]:
    text = path.read_text()
    if path.suffix.lower() == ".json":
        payload = json.loads(text)
        if isinstance(payload, dict):
            payload = payload.get("patterns") or payload.get("entries") or []
        return [dict(item) for item in payload if isinstance(item, dict)]
    rows: list[dict[str, Any]] = []
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        rows.append({"id": parts[0], "name": parts[1], "pattern": parts[2]})
    return rows


def _prosite_pattern_to_regex(pattern: str) -> str:
    text = pattern.strip().strip(".").replace("-", "")
    text = re.sub(r"x\((\d+)\)", r".{\1}", text, flags=re.I)
    text = re.sub(r"x\((\d+),(\d+)\)", r".{\1,\2}", text, flags=re.I)
    text = re.sub(r"x", ".", text, flags=re.I)
    text = text.replace("{", "[^").replace("}", "]")
    return text


def _split_go_terms(value: str) -> list[str]:
    return [item.strip() for item in re.split(r"[|;]", value or "") if item.strip()]


def _domain_scan_summary(
    *,
    source: str,
    domain_id: str,
    domain_name: str,
    start: str,
    end: str,
    score: str,
) -> str:
    pieces = [f"{source} hit {domain_id or 'domain'}"]
    if domain_name:
        pieces.append(f"({domain_name})")
    if start and end:
        pieces.append(f"at residues {start}-{end}")
    if score:
        pieces.append(f"score={score}")
    return " ".join(pieces)


def _domain_evidence_type(value: str) -> str:
    text = str(value)
    if "IPR" in text:
        return "interpro"
    if "PS" in text or "PROSITE" in text.upper():
        return "prosite"
    if "SM" in text:
        return "smart"
    if "PF" in text or "PFAM" in text.upper():
        return "pfam"
    return "context_only"


def _dedupe_tool_predictions(predictions: list[dict[str, Any]]) -> list[dict[str, Any]]:
    deduped: list[dict[str, Any]] = []
    seen: set[str] = set()
    for prediction in predictions:
        key = json.dumps(prediction, sort_keys=True, default=str)
        if key in seen:
            continue
        seen.add(key)
        deduped.append(prediction)
    return deduped


def _command_available(binary: str) -> bool:
    path = Path(binary)
    if path.parent != Path("."):
        return path.exists() and path.is_file()
    return shutil.which(binary) is not None


def _load_cached_blast_result(
    *,
    cache_dir: Path,
    output_dir: Path,
    packet: ProteinPacket,
    mapping_file: Path | None,
    ref_dir: Path,
    min_probabilities: Mapping[str, float] | None,
    rerun_profile: Mapping[str, Any],
) -> LocalToolResult | None:
    if not config.ENABLE_LOCAL_RERUN_CACHE:
        return None
    filenames = [
        "query.fasta",
        "blast_rerun_raw.tsv",
        "blast_rerun_annotated.tsv",
        "blast_rerun_metadata.json",
    ]
    if not all((cache_dir / filename).exists() for filename in filenames[1:]):
        return None
    _copy_cached_files(cache_dir, output_dir, filenames)
    annotated_path = output_dir / "blast_rerun_annotated.tsv"
    metadata_path = output_dir / "blast_rerun_metadata.json"
    rows = _read_tsv_dicts(annotated_path)
    useful_rows = [row for row in rows if _useful_blast_row(row, rerun_profile)]
    predictions = _normalized_predictions(
        tool="blast",
        annotated_path=annotated_path,
        mapping_file=mapping_file,
        ref_dir=ref_dir,
        protein_id=packet.protein_id,
        min_probabilities=min_probabilities,
    )
    predictions = [
        _mark_rerun_prediction(prediction, "blast_rerun_cache")
        for prediction in predictions
        if _useful_blast_prediction(prediction, rerun_profile)
    ]
    evidence = [_blast_evidence(row) for row in useful_rows[:3]]
    action = _cached_action(metadata_path, "Reused cached BLAST rerun result.")
    action.input_source = str(output_dir / "query.fasta")
    action.output_files = [
        str(path)
        for path in (
            output_dir / "query.fasta",
            output_dir / "blast_rerun_raw.tsv",
            annotated_path,
            metadata_path,
        )
        if path.exists()
    ]
    action.runtime_seconds = 0.0
    action.evidence_added = bool(predictions)
    action.new_hits_count = len(predictions)
    action.top_hit_summary = evidence[0].summary if evidence else action.top_hit_summary
    _apply_profile_to_action(action, rerun_profile)
    return LocalToolResult(action, evidence, predictions)


def _load_cached_foldseek_result(
    *,
    cache_dir: Path,
    output_dir: Path,
    packet: ProteinPacket,
    mapping_file: Path | None,
    ref_dir: Path,
    min_probabilities: Mapping[str, float] | None,
    rerun_profile: Mapping[str, Any],
) -> LocalToolResult | None:
    if not config.ENABLE_LOCAL_RERUN_CACHE:
        return None
    filenames = [
        "query.pdb",
        "foldseek_rerun_raw.tsv",
        "foldseek_rerun_unfiltered.tsv",
        "foldseek_rerun_filtered.tsv",
        "foldseek_rerun_metadata.json",
    ]
    if not all((cache_dir / filename).exists() for filename in filenames[1:]):
        return None
    _copy_cached_files(cache_dir, output_dir, filenames)
    filtered_path = output_dir / "foldseek_rerun_filtered.tsv"
    metadata_path = output_dir / "foldseek_rerun_metadata.json"
    rows = _read_tsv_dicts(filtered_path)
    useful_rows = [row for row in rows if _useful_foldseek_row(row, rerun_profile)]
    predictions = _normalized_predictions(
        tool="foldseek",
        annotated_path=filtered_path,
        mapping_file=mapping_file,
        ref_dir=ref_dir,
        protein_id=packet.protein_id,
        min_probabilities=min_probabilities,
    )
    predictions = [
        _mark_rerun_prediction(prediction, "foldseek_rerun_cache")
        for prediction in predictions
        if _useful_foldseek_prediction(prediction, rerun_profile)
    ]
    evidence = [_foldseek_evidence(row) for row in useful_rows[:3]]
    action = _cached_action(metadata_path, "Reused cached Foldseek rerun result.")
    action.input_source = str(output_dir / "query.pdb")
    action.output_files = [
        str(path)
        for path in (
            output_dir / "query.pdb",
            output_dir / "foldseek_rerun_raw.tsv",
            output_dir / "foldseek_rerun_unfiltered.tsv",
            filtered_path,
            metadata_path,
        )
        if path.exists()
    ]
    action.runtime_seconds = 0.0
    action.evidence_added = bool(predictions)
    action.new_hits_count = len(predictions)
    action.top_hit_summary = evidence[0].summary if evidence else action.top_hit_summary
    _apply_profile_to_action(action, rerun_profile, is_foldseek=True)
    return LocalToolResult(action, evidence, predictions)


def _load_cached_trembl_blast_result(
    *,
    cache_dir: Path,
    output_dir: Path,
    packet: ProteinPacket,
    mapping_file: Path | None,
    ref_dir: Path,
    min_probabilities: Mapping[str, float] | None,
    rerun_profile: Mapping[str, Any],
) -> LocalToolResult | None:
    if not config.ENABLE_LOCAL_RERUN_CACHE:
        return None
    filenames = [
        "query.fasta",
        "trembl_blast_rerun_raw.tsv",
        "trembl_blast_rerun_annotated.tsv",
        "trembl_blast_rerun_metadata.json",
    ]
    if not all((cache_dir / filename).exists() for filename in filenames[1:]):
        return None
    _copy_cached_files(cache_dir, output_dir, filenames)
    annotated_path = output_dir / "trembl_blast_rerun_annotated.tsv"
    metadata_path = output_dir / "trembl_blast_rerun_metadata.json"
    rows = _read_tsv_dicts(annotated_path)
    useful_rows = [row for row in rows if _useful_blast_row(row, rerun_profile)]
    predictions = _normalized_predictions(
        tool="blast",
        annotated_path=annotated_path,
        mapping_file=mapping_file,
        ref_dir=ref_dir,
        protein_id=packet.protein_id,
        min_probabilities=min_probabilities,
    )
    predictions = [
        _mark_rerun_prediction({**prediction, "tool": "trembl_blast"}, "trembl_blast_rerun_cache")
        for prediction in predictions
        if _useful_blast_prediction(prediction, rerun_profile)
    ]
    evidence = [_blast_evidence(row, source_label="TrEMBL BLAST rerun") for row in useful_rows[:3]]
    action = _cached_action(metadata_path, "Reused cached TrEMBL BLAST rerun result.")
    action.input_source = str(output_dir / "query.fasta")
    action.output_files = [
        str(path)
        for path in (
            output_dir / "query.fasta",
            output_dir / "trembl_blast_rerun_raw.tsv",
            annotated_path,
            metadata_path,
        )
        if path.exists()
    ]
    action.runtime_seconds = 0.0
    action.evidence_added = bool(predictions)
    action.new_hits_count = len(predictions)
    action.top_hit_summary = evidence[0].summary if evidence else action.top_hit_summary
    _apply_profile_to_action(action, rerun_profile)
    return LocalToolResult(action, evidence, predictions)


def _cached_action(metadata_path: Path, prefix: str) -> FollowUpAction:
    payload = json.loads(metadata_path.read_text())
    action = FollowUpAction.model_validate(payload.get("action", {}))
    if not action.summary.startswith(prefix):
        action.summary = f"{prefix} {action.summary}".strip()
    return action


def _public_blast_parameters(profile: Mapping[str, Any]) -> dict[str, Any]:
    return {
        "profile": profile.get("name"),
        "evalue": profile.get("evalue"),
        "min_qcov": profile.get("min_qcov"),
        "min_pident": profile.get("min_pident"),
        "max_targets": profile.get("max_targets"),
        "bitscore_floor": profile.get("bitscore_floor"),
        "candidate_focus": profile.get("candidate_focus") or [],
    }


def _public_foldseek_parameters(profile: Mapping[str, Any]) -> dict[str, Any]:
    return {
        "profile": profile.get("name"),
        "max_targets": profile.get("max_targets"),
        "min_bits": profile.get("min_bits"),
        "min_qtmscore": profile.get("min_qtmscore"),
        "min_ttmscore": profile.get("min_ttmscore"),
        "candidate_focus": profile.get("candidate_focus") or [],
    }


def _apply_profile_to_action(
    action: FollowUpAction, profile: Mapping[str, Any], *, is_foldseek: bool = False
) -> None:
    action.rerun_profile = str(profile.get("name") or "")
    action.rerun_profile_reason = str(profile.get("reason") or "")
    action.rerun_parameters = (
        _public_foldseek_parameters(profile) if is_foldseek else _public_blast_parameters(profile)
    )
    action.llm_feedback_used = [str(item) for item in profile.get("feedback_used") or []]


def _tool_cache_dir(tool: str, key: str) -> Path:
    return config.CACHE_ROOT / "local_reruns" / tool / key


def _blast_cache_key(query_record: Mapping[str, str], rerun_profile: Mapping[str, Any]) -> str:
    return _hash_payload(
        {
            "tool": "blast",
            "sequence": query_record.get("sequence", ""),
            "db": str(config.BLAST_DB_PATH),
            "db_label": config.BLAST_DB_LABEL,
            "profile": rerun_profile.get("name"),
            "evalue": rerun_profile.get("evalue"),
            "qcov": rerun_profile.get("min_qcov"),
            "pident": rerun_profile.get("min_pident"),
            "bitscore_floor": rerun_profile.get("bitscore_floor"),
            "max_targets": rerun_profile.get("max_targets"),
        }
    )


def _trembl_blast_cache_key(query_record: Mapping[str, str], rerun_profile: Mapping[str, Any]) -> str:
    return _hash_payload(
        {
            "tool": "trembl_blast",
            "sequence": query_record.get("sequence", ""),
            "db": str(config.TREMBL_BLAST_DB_PATH or ""),
            "db_label": config.TREMBL_DB_LABEL,
            "map_dir": str(config.TREMBL_REF_DIR),
            "api_mapping": config.ENABLE_TREMBL_API_MAPPING,
            "profile": rerun_profile.get("name"),
            "evalue": rerun_profile.get("evalue"),
            "qcov": rerun_profile.get("min_qcov"),
            "pident": rerun_profile.get("min_pident"),
            "bitscore_floor": rerun_profile.get("bitscore_floor"),
            "max_targets": rerun_profile.get("max_targets"),
        }
    )


def _foldseek_cache_key(query_pdb_source: Path, rerun_profile: Mapping[str, Any]) -> str:
    return _hash_payload(
        {
            "tool": "foldseek",
            "pdb_sha256": _file_sha256(query_pdb_source),
            "db": str(config.FOLDSEEK_DB_PATH),
            "db_label": config.FOLDSEEK_DB_LABEL,
            "profile": rerun_profile.get("name"),
            "bits": rerun_profile.get("min_bits"),
            "qtmscore": rerun_profile.get("min_qtmscore"),
            "ttmscore": rerun_profile.get("min_ttmscore"),
            "max_targets": rerun_profile.get("max_targets"),
        }
    )


def _store_tool_cache(cache_dir: Path, paths: list[Path]) -> None:
    if not config.ENABLE_LOCAL_RERUN_CACHE:
        return
    cache_dir.mkdir(parents=True, exist_ok=True)
    for path in paths:
        if path.exists():
            target_name = "query.pdb" if path.suffix.lower() == ".pdb" else path.name
            shutil.copyfile(path, cache_dir / target_name)


def _copy_cached_files(cache_dir: Path, output_dir: Path, filenames: list[str]) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    for filename in filenames:
        source = cache_dir / filename
        if not source.exists():
            continue
        target = output_dir / filename
        shutil.copyfile(source, target)


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _hash_payload(payload: Mapping[str, Any]) -> str:
    text = json.dumps(payload, sort_keys=True, default=str)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:24]


def _path_or_prefix_exists(path: Path) -> bool:
    if path.exists():
        return True
    parent = path.parent if str(path.parent) else Path(".")
    return parent.exists() and any(parent.glob(path.name + "*"))


def _query_record(packet: ProteinPacket, mapping_file: Path | None) -> dict[str, str] | None:
    if not mapping_file or not mapping_file.exists():
        return None
    mapping = json.loads(mapping_file.read_text())
    for internal_id, info in mapping.items():
        original_id = str(info[0]) if info else internal_id
        if original_id == packet.protein_id or internal_id == packet.protein_id:
            sequence = str(info[2]) if len(info) > 2 else ""
            if not sequence:
                return None
            return {
                "internal_id": internal_id,
                "original_id": original_id,
                "description": str(info[1]) if len(info) > 1 else packet.description,
                "sequence": sequence,
            }
    return None


def _write_query_fasta(path: Path, query_record: Mapping[str, str], packet: ProteinPacket) -> None:
    header = f">{query_record['internal_id']} {query_record.get('description') or packet.description}".strip()
    sequence = re.sub(r"\s+", "", query_record["sequence"])
    wrapped = "\n".join(sequence[index : index + 80] for index in range(0, len(sequence), 80))
    path.write_text(f"{header}\n{wrapped}\n")


def _find_query_pdb(
    packet: ProteinPacket, mapping_file: Path | None, manifest: Mapping[str, Any]
) -> Path | None:
    ids = [packet.protein_id]
    record = _query_record(packet, mapping_file)
    if record:
        ids.insert(0, record["internal_id"])
    candidate_names = []
    for value in ids:
        normalized = _normalized_id(value)
        candidate_names.extend([f"{normalized}.pdb", f"{value}.pdb"])

    pdb_dirs: list[Path] = []
    for key in ("pdb_dir", "structure_dir"):
        if manifest.get(key):
            pdb_dirs.append(Path(str(manifest[key])))
    if config.FOLDSEEK_PDB_DIR:
        pdb_dirs.append(Path(config.FOLDSEEK_PDB_DIR))
    pdb_dirs.append(config.EXAMPLE_ROOT / "structures" / "foldseek_pdbs")
    if manifest.get("job_dir"):
        job_dir = Path(str(manifest["job_dir"]))
        pdb_dirs.extend([job_dir / "inputs", job_dir / "structures", job_dir])

    for directory in pdb_dirs:
        if not directory.exists():
            continue
        for name in candidate_names:
            candidate = directory / name
            if candidate.exists():
                return candidate
    return None


def _query_internal_id(packet: ProteinPacket, mapping_file: Path | None) -> str:
    record = _query_record(packet, mapping_file)
    if record:
        return _normalized_id(record["internal_id"])
    return _normalized_id(packet.protein_id)


def _folddisco_query_spec(pdb_path: Path) -> str:
    residues: list[str] = []
    seen: set[tuple[str, str, str]] = set()
    for line in pdb_path.read_text(errors="ignore").splitlines():
        if not line.startswith("ATOM"):
            continue
        atom_name = line[12:16].strip()
        if atom_name != "CA":
            continue
        chain_id = (line[21:22].strip() or "A")
        residue_number = line[22:26].strip()
        insertion_code = line[26:27].strip()
        key = (chain_id, residue_number, insertion_code)
        if key in seen or not residue_number:
            continue
        seen.add(key)
        residues.append(residue_number)
        if len(residues) >= 40:
            break
    if len(residues) < 3:
        return ""
    start = residues[0]
    end = residues[-1]
    return f"{start}-{end}" if start != end else ",".join(residues)


def _normalized_id(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", value.lower()).strip("_")


def _run_command(command: list[str], *, timeout_seconds: int) -> dict[str, Any]:
    start = time.perf_counter()
    try:
        completed = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
            timeout=timeout_seconds,
        )
        return {
            "exit_code": completed.returncode,
            "stdout": completed.stdout[-2000:],
            "stderr": completed.stderr[-2000:],
            "runtime_seconds": round(time.perf_counter() - start, 3),
        }
    except subprocess.TimeoutExpired as exc:
        stdout = (exc.stdout or "") if isinstance(exc.stdout, str) else ""
        stderr = (exc.stderr or "") if isinstance(exc.stderr, str) else ""
        return {
            "exit_code": 124,
            "stdout": stdout[-2000:],
            "stderr": (stderr or f"Timed out after {timeout_seconds}s")[-2000:],
            "runtime_seconds": round(time.perf_counter() - start, 3),
        }


def _normalized_predictions(
    *,
    tool: str,
    annotated_path: Path,
    mapping_file: Path | None,
    ref_dir: Path,
    protein_id: str,
    min_probabilities: Mapping[str, float] | None,
) -> list[dict[str, Any]]:
    if not mapping_file or not mapping_file.exists() or not annotated_path.exists():
        return []
    records = normalize_inputs(
        selected_tools=[tool],
        ref_dir=ref_dir,
        mapping_file=mapping_file,
        tool_files={tool: annotated_path},
        min_probabilities=min_probabilities,
    )
    return [dict(item) for item in records.get(protein_id, {}).get("predictions", [])]


def _mark_rerun_prediction(prediction: dict[str, Any], source: str) -> dict[str, Any]:
    marked = dict(prediction)
    marked["followup_source"] = source
    return marked


def _useful_blast_prediction(
    prediction: Mapping[str, Any], rerun_profile: Mapping[str, Any] | None = None
) -> bool:
    profile = rerun_profile or _blast_profile_from_plan(None)
    if not _prediction_has_ec_or_go(prediction):
        return False
    return (
        _float(prediction.get("pident")) >= float(profile["min_pident"])
        and _float(prediction.get("qcovs")) >= float(profile["min_qcov"])
        and (
            _float(prediction.get("evalue")) <= float(profile["evalue"])
            or _float(prediction.get("bitscore")) >= float(profile["bitscore_floor"])
        )
    )


def _useful_foldseek_prediction(
    prediction: Mapping[str, Any], rerun_profile: Mapping[str, Any] | None = None
) -> bool:
    profile = rerun_profile or _foldseek_profile_from_plan(None)
    if not _prediction_has_ec_or_go(prediction):
        return False
    return (
        _float(prediction.get("bits")) >= float(profile["min_bits"])
        and _float(prediction.get("qtmscore")) >= float(profile["min_qtmscore"])
        and _float(prediction.get("ttmscore")) >= float(profile["min_ttmscore"])
    )


def _useful_blast_row(
    row: Mapping[str, str], rerun_profile: Mapping[str, Any] | None = None
) -> bool:
    profile = rerun_profile or _blast_profile_from_plan(None)
    return (
        bool(_split_terms(row.get("EC_numbers")) or _split_terms(row.get("GO_terms")))
        and _float(row.get("pident")) >= float(profile["min_pident"])
        and _float(row.get("qcovs")) >= float(profile["min_qcov"])
        and (
            _float(row.get("evalue")) <= float(profile["evalue"])
            or _float(row.get("bitscore")) >= float(profile["bitscore_floor"])
        )
    )


def _useful_foldseek_row(
    row: Mapping[str, str], rerun_profile: Mapping[str, Any] | None = None
) -> bool:
    profile = rerun_profile or _foldseek_profile_from_plan(None)
    return (
        bool(_split_terms(row.get("EC_numbers")) or _split_terms(row.get("GO_terms")))
        and _float(row.get("bits")) >= float(profile["min_bits"])
        and _float(row.get("qtmscore")) >= float(profile["min_qtmscore"])
        and _float(row.get("ttmscore")) >= float(profile["min_ttmscore"])
    )


def _prediction_has_ec_or_go(prediction: Mapping[str, Any]) -> bool:
    ec_value = prediction.get("EC_ID")
    if isinstance(ec_value, list):
        if any(value for value in ec_value):
            return True
    elif ec_value:
        return True
    return bool(prediction.get("GO_term"))


def _blast_evidence(row: Mapping[str, str], *, source_label: str = "BLAST rerun") -> FollowUpEvidence:
    ec_terms = _split_terms(row.get("EC_numbers"))
    go_terms = _split_terms(row.get("GO_terms"))
    rhea_ids = _split_terms(row.get("Rhea_IDs"))
    metrics = {
        "pident": row.get("pident", ""),
        "qcovs": row.get("qcovs", ""),
        "evalue": row.get("evalue", ""),
        "bitscore": row.get("bitscore", ""),
    }
    candidate = ec_terms[0] if ec_terms else ""
    hit_id = row.get("uniprot_acc", "") or row.get("sseqid", "")
    summary = (
        f"{source_label} hit {hit_id or 'unknown hit'}"
        f" with pident={metrics['pident']}, qcovs={metrics['qcovs']}, evalue={metrics['evalue']}"
    )
    return FollowUpEvidence(
        source=source_label,
        evidence_type="homology",
        candidate_call=candidate,
        evidence_added=True,
        summary=summary,
        metrics=metrics,
        hit_id=hit_id,
        ec_terms=ec_terms,
        go_terms=go_terms,
        rhea_ids=rhea_ids,
    )


def _foldseek_evidence(row: Mapping[str, str]) -> FollowUpEvidence:
    ec_terms = _split_terms(row.get("EC_numbers"))
    go_terms = _split_terms(row.get("GO_terms"))
    rhea_ids = _split_terms(row.get("Rhea_IDs"))
    metrics = {
        "bits": row.get("bits", ""),
        "evalue": row.get("evalue", ""),
        "qtmscore": row.get("qtmscore", ""),
        "ttmscore": row.get("ttmscore", ""),
    }
    candidate = ec_terms[0] if ec_terms else ""
    hit_id = row.get("uniprot_acc", "") or row.get("target", "")
    hit_title = row.get("theader", "")
    summary = (
        f"Foldseek rerun hit {hit_id or 'unknown hit'}"
        f" with bits={metrics['bits']}, qTM={metrics['qtmscore']}, tTM={metrics['ttmscore']}"
    )
    return FollowUpEvidence(
        source="Foldseek rerun",
        evidence_type="homology_structure",
        candidate_call=candidate,
        evidence_added=True,
        summary=summary,
        metrics=metrics,
        hit_id=hit_id,
        hit_title=hit_title,
        ec_terms=ec_terms,
        go_terms=go_terms,
        rhea_ids=rhea_ids,
    )


def _annotate_blast_raw(
    raw_path: Path,
    annotated_path: Path,
    ref_dir: Path,
    *,
    map_prefix: str = "sprot",
) -> None:
    go_dict, ec_dict, rhea_dict = _annotation_dicts(ref_dir, map_prefix)
    api_annotations: dict[str, dict[str, Any]] = {}
    columns = [
        "qseqid",
        "sseqid",
        "pident",
        "length",
        "qstart",
        "qend",
        "sstart",
        "send",
        "qcovs",
        "qcovhsp",
        "evalue",
        "bitscore",
    ]
    raw_rows: list[dict[str, str]] = []
    accessions: list[str] = []
    with raw_path.open("r", encoding="utf-8", newline="") as source:
        reader = csv.reader(source, delimiter="\t")
        for values in reader:
            if not values:
                continue
            row = {column: values[index] if index < len(values) else "" for index, column in enumerate(columns)}
            accession = _uniprot_from_blast_subject(row.get("sseqid", ""))
            row["uniprot_acc"] = accession
            raw_rows.append(row)
            if accession and map_prefix == "trembl" and _missing_local_annotation(accession, go_dict, ec_dict, rhea_dict):
                accessions.append(accession)
    if map_prefix == "trembl" and accessions and config.ENABLE_TREMBL_API_MAPPING:
        api_annotations = fetch_tr_embl_annotations(accessions)

    with annotated_path.open("w", encoding="utf-8", newline="") as destination:
        writer = csv.DictWriter(
            destination,
            delimiter="\t",
            fieldnames=[
                "qseqid",
                "uniprot_acc",
                "pident",
                "qcovs",
                "evalue",
                "bitscore",
                "GO_terms",
                "EC_numbers",
                "Rhea_IDs",
                "protein_name",
            ],
        )
        writer.writeheader()
        for row in raw_rows:
            accession = row.get("uniprot_acc", "")
            api_row = api_annotations.get(accession, {})
            writer.writerow(
                {
                    "qseqid": row.get("qseqid", ""),
                    "uniprot_acc": accession,
                    "pident": row.get("pident", ""),
                    "qcovs": row.get("qcovs", ""),
                    "evalue": row.get("evalue", ""),
                    "bitscore": row.get("bitscore", ""),
                    "GO_terms": _join_annotation(go_dict.get(accession, []) or api_row.get("go_terms", [])),
                    "EC_numbers": _join_annotation(ec_dict.get(accession, []) or api_row.get("ec_terms", [])),
                    "Rhea_IDs": _join_annotation(rhea_dict.get(accession, []) or api_row.get("rhea_ids", [])),
                    "protein_name": api_row.get("protein_name", ""),
                }
            )


def _annotate_foldseek_raw(raw_path: Path, output_prefix: Path, ref_dir: Path) -> None:
    go_dict, ec_dict, rhea_dict = _annotation_dicts(ref_dir, "sprot")
    unfiltered_path = output_prefix.with_name(output_prefix.name + "_unfiltered.tsv")
    filtered_path = output_prefix.with_name(output_prefix.name + "_filtered.tsv")
    rows = _read_tsv_dicts(raw_path)
    annotated_rows: list[dict[str, Any]] = []
    for row in rows:
        accession = _uniprot_from_foldseek_target(row.get("target", ""))
        annotated = dict(row)
        annotated["uniprot_acc"] = accession
        annotated["GO_terms"] = _join_annotation(go_dict.get(accession, []))
        annotated["EC_numbers"] = _join_annotation(ec_dict.get(accession, []))
        annotated["Rhea_IDs"] = _join_annotation(rhea_dict.get(accession, []))
        annotated_rows.append(annotated)

    _write_tsv_dicts(unfiltered_path, annotated_rows)
    filtered_rows = [row for row in annotated_rows if _useful_foldseek_row(row)]
    filtered_fields = [
        "query",
        "uniprot_acc",
        "bits",
        "evalue",
        "prob",
        "qtmscore",
        "ttmscore",
        "GO_terms",
        "EC_numbers",
        "Rhea_IDs",
        "theader",
        "taxname",
    ]
    _write_tsv_dicts(
        filtered_path,
        [{field: row.get(field, "") for field in filtered_fields} for row in filtered_rows],
        fieldnames=filtered_fields,
    )


def _annotation_dicts(
    ref_dir: Path, map_prefix: str
) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    return (
        _load_annotation_dict(ref_dir / f"{map_prefix}_go_dict.json", map_prefix),
        _load_annotation_dict(ref_dir / f"{map_prefix}_ec_dict.json", map_prefix),
        _load_annotation_dict(ref_dir / f"{map_prefix}_rhea_dict.json", map_prefix),
    )


def _load_annotation_dict(path: Path, map_prefix: str) -> dict[str, Any]:
    if path.exists():
        return json.loads(path.read_text())
    if map_prefix == "trembl" and config.ENABLE_TREMBL_API_MAPPING:
        return {}
    raise FileNotFoundError(path)


def _missing_local_annotation(
    accession: str,
    go_dict: Mapping[str, Any],
    ec_dict: Mapping[str, Any],
    rhea_dict: Mapping[str, Any],
) -> bool:
    return not (go_dict.get(accession) or ec_dict.get(accession) or rhea_dict.get(accession))


def _uniprot_from_blast_subject(value: str) -> str:
    match = re.search(r"(?:sp|tr)\|([^|]+)\|", value)
    return match.group(1) if match else value


def _uniprot_from_foldseek_target(value: str) -> str:
    parts = value.split("-")
    return parts[1] if len(parts) > 1 else value


def _uniprot_from_structure_target(value: str) -> str:
    text = str(value or "").strip()
    if not text:
        return ""
    name = Path(text).name
    if name.endswith(".pdb"):
        name = name[:-4]
    if name.startswith("AF-"):
        return _uniprot_from_foldseek_target(name)
    return name


def _join_annotation(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, list):
        return ";".join(str(item) for item in value if str(item))
    return str(value)


def _write_tsv_dicts(
    path: Path,
    rows: list[Mapping[str, Any]],
    fieldnames: list[str] | None = None,
) -> None:
    if fieldnames is None:
        fieldnames = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def _read_tsv_dicts(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    lines = path.read_text().splitlines()
    if not lines:
        return []
    headers = lines[0].split("\t")
    rows: list[dict[str, str]] = []
    for line in lines[1:]:
        if not line.strip():
            continue
        values = line.split("\t")
        rows.append({header: values[index] if index < len(values) else "" for index, header in enumerate(headers)})
    return rows


def _split_terms(value: Any) -> list[str]:
    if value is None:
        return []
    return [item.strip() for item in str(value).split(";") if item.strip()]


def _write_metadata(path: Path, *, action: FollowUpAction, stdout: str = "", stderr: str = "") -> None:
    path.write_text(
        json.dumps(
            {
                "action": action.model_dump(exclude_none=True),
                "stdout_excerpt": stdout[-2000:],
                "stderr_excerpt": stderr[-2000:],
            },
            indent=2,
        )
    )


def _command_summary(command: list[str]) -> str:
    if not command:
        return ""
    return " ".join(command[:8]) + (" ..." if len(command) > 8 else "")


def _stderr_summary(prefix: str, run: Mapping[str, Any]) -> str:
    stderr = str(run.get("stderr") or "").strip()
    if stderr:
        return f"{prefix}: {stderr[:300]}"
    return prefix


def _float(value: Any) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0
