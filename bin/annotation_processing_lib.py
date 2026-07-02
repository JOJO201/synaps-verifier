#!/usr/bin/env python3
"""Reusable parsing helpers for SYNAPS tool outputs.

This module intentionally avoids the GO DAG dependency used by
`process_all_results.py` so it can be imported by lightweight tools such as the
web verifier. It focuses on:

* loading the static reference dictionaries
* parsing raw tool outputs into a compiled prediction dictionary
* replacing obsolete GO/EC identifiers where mappings exist
* deduplicating exact duplicate predictions

The resulting shape mirrors the compiled `*_ALL_ANNOTATIONS.json` files closely
enough for candidate generation and adjudication.
"""

from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, MutableMapping, Optional


@dataclass
class ReferenceData:
    ec_dict: Dict[str, list]
    go_dict: Dict[str, list]
    obsolete_gos: Dict[str, list]
    transferred_ecs: Dict[str, list]


def load_reference_data(ref_dir: Path) -> ReferenceData:
    return ReferenceData(
        ec_dict=json.loads((ref_dir / "ec_dict.json").read_text()),
        go_dict=json.loads((ref_dir / "go_dict.json").read_text()),
        obsolete_gos=json.loads((ref_dir / "obsolete_gos.json").read_text()),
        transferred_ecs=json.loads((ref_dir / "transferred_ecs.json").read_text()),
    )


def load_mapping_records(mapping_file: Path) -> Dict[str, Dict[str, Any]]:
    mapping = json.loads(mapping_file.read_text())
    records: Dict[str, Dict[str, Any]] = {}
    for internal_id, info in mapping.items():
        original_id = info[0]
        description = info[1] if len(info) > 1 else ""
        sequence = info[2] if len(info) > 2 else ""
        records[internal_id] = {
            "original_id": original_id,
            "description": description,
            "sequence": sequence,
            "protein_length": len(sequence or ""),
            "predictions": [],
        }
    return records


def _blank(value: Any) -> bool:
    return value is None or value == "" or str(value).lower() == "nan"


def _split_annotation_field(value: Any) -> List[str]:
    if _blank(value):
        return []
    return [item.strip() for item in str(value).split(";") if item.strip()]


def append_go_prediction(
    tool: str,
    go_term: str,
    ref_data: ReferenceData,
    probability: Optional[float] = None,
    extra_fields: Optional[Mapping[str, Any]] = None,
) -> Optional[Dict[str, Any]]:
    go_info = ref_data.go_dict.get(go_term)
    if not go_info:
        return None
    prediction: Dict[str, Any] = {
        "tool": tool,
        "GO_term": go_term,
        "GO_namespace": go_info[1],
        "GO_name": go_info[0],
        "GO_description": go_info[2],
    }
    if probability is not None:
        prediction["probability"] = probability
    if extra_fields:
        prediction.update(extra_fields)
    ec_id = go_info[3]
    ec_name = go_info[4]
    rhea_id = go_info[5]
    rhea_description = go_info[6]
    if ec_id:
        prediction["EC_ID"] = ec_id
        prediction["EC_name"] = ec_name
    if rhea_id:
        prediction["Rhea_ID"] = rhea_id
        prediction["Rhea_description"] = rhea_description
    return prediction


def append_ec_prediction(
    tool: str,
    ec_id: str,
    ref_data: ReferenceData,
    probability: Optional[float] = None,
    extra_fields: Optional[Mapping[str, Any]] = None,
) -> Optional[Dict[str, Any]]:
    ec_info = ref_data.ec_dict.get(ec_id)
    if not ec_info:
        return None
    prediction: Dict[str, Any] = {
        "tool": tool,
        "EC_ID": ec_id,
        "EC_description": ec_info[0],
    }
    if probability is not None:
        prediction["probability"] = probability
    if extra_fields:
        prediction.update(extra_fields)
    if len(ec_info) > 1 and ec_info[1]:
        prediction["Rhea_ID"] = ec_info[1]
    if len(ec_info) > 2 and ec_info[2]:
        prediction["GO_term"] = ec_info[2]
    return prediction


def _append_prediction(
    destination: MutableMapping[str, Dict[str, Any]],
    fasta_id: str,
    prediction: Optional[Dict[str, Any]],
) -> None:
    if prediction is None or fasta_id not in destination:
        return
    destination[fasta_id]["predictions"].append(prediction)


def replace_obsolete_terms(
    tool: str,
    fasta_id: str,
    probability: Optional[float],
    go_terms: Iterable[str],
    ec_numbers: Iterable[str],
    destination: MutableMapping[str, Dict[str, Any]],
    ref_data: ReferenceData,
    extra_fields: Optional[Mapping[str, Any]] = None,
) -> None:
    seen_go_terms = set()
    for prediction in destination.get(fasta_id, {}).get("predictions", []):
        if prediction.get("tool") != tool:
            continue
        go_value = prediction.get("GO_term")
        if isinstance(go_value, list):
            seen_go_terms.update(go_value)
        elif go_value:
            seen_go_terms.add(go_value)
    for go_term in go_terms:
        replacements = ref_data.obsolete_gos.get(go_term, [go_term])
        for replacement_id in replacements:
            if replacement_id in seen_go_terms:
                continue
            prediction = append_go_prediction(
                tool,
                replacement_id,
                ref_data,
                probability=probability,
                extra_fields=extra_fields,
            )
            if prediction:
                _append_prediction(destination, fasta_id, prediction)
                seen_go_terms.add(replacement_id)

    for ec_number in ec_numbers:
        replacements = ref_data.transferred_ecs.get(ec_number, [ec_number])
        for replacement_id in replacements:
            prediction = append_ec_prediction(
                tool,
                replacement_id,
                ref_data,
                probability=probability,
                extra_fields=extra_fields,
            )
            _append_prediction(destination, fasta_id, prediction)


def process_blast_results(
    destination: MutableMapping[str, Dict[str, Any]],
    result_file: Path,
    ref_data: ReferenceData,
) -> None:
    with result_file.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            fasta_id = row["qseqid"]
            extra_fields = {
                "uniprot_acc": row.get("uniprot_acc") or row.get("sseqid") or "",
                "hit_id": row.get("uniprot_acc") or row.get("sseqid") or "",
                "pident": _to_float(row.get("pident")),
                "qcovs": _to_float(row.get("qcovs")),
                "evalue": _to_float(row.get("evalue")),
                "bitscore": _to_float(row.get("bitscore")),
            }
            replace_obsolete_terms(
                "blast",
                fasta_id,
                None,
                _split_annotation_field(row.get("GO_terms")),
                _split_annotation_field(row.get("EC_numbers")),
                destination,
                ref_data,
                extra_fields=extra_fields,
            )


def process_foldseek_results(
    destination: MutableMapping[str, Dict[str, Any]],
    result_file: Path,
    ref_data: ReferenceData,
) -> None:
    with result_file.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            fasta_id = row["query"]
            extra_fields = {
                "uniprot_acc": row.get("uniprot_acc") or row.get("target") or "",
                "hit_id": row.get("uniprot_acc") or row.get("target") or "",
                "hit_title": row.get("theader") or "",
                "hit_taxname": row.get("taxname") or "",
                "qtmscore": _to_float(row.get("qtmscore")),
                "ttmscore": _to_float(row.get("ttmscore")),
                "bits": _to_float(row.get("bits")),
                "evalue": _to_float(row.get("evalue")),
            }
            replace_obsolete_terms(
                "foldseek",
                fasta_id,
                None,
                _split_annotation_field(row.get("GO_terms")),
                _split_annotation_field(row.get("EC_numbers")),
                destination,
                ref_data,
                extra_fields=extra_fields,
            )


def process_clean_results(
    destination: MutableMapping[str, Dict[str, Any]],
    result_file: Path,
    ref_data: ReferenceData,
    cutoff: float,
) -> None:
    with result_file.open("r", encoding="utf-8") as handle:
        reader = csv.reader(handle)
        next(reader, None)
        for row in reader:
            if not row or not any(cell.strip() for cell in row):
                continue
            fasta_id = row[0].split()[0]
            for col in row[1:]:
                if not col.strip():
                    continue
                ec_prediction, probability_str = col.split("/")
                probability = float(probability_str)
                if probability < cutoff:
                    continue
                ec_number = ec_prediction[3:]
                replace_obsolete_terms(
                    "clean",
                    fasta_id,
                    probability,
                    [],
                    [ec_number],
                    destination,
                    ref_data,
                )


def process_deepgose_results(
    destination: MutableMapping[str, Dict[str, Any]],
    result_file: Path,
    ref_data: ReferenceData,
    cutoff: float,
) -> None:
    with result_file.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            probability = _to_float(row.get("confidence"))
            if probability < cutoff:
                continue
            replace_obsolete_terms(
                "deepgose",
                row["fasta_id"].split()[0],
                probability,
                [row["predicted_label"]],
                [],
                destination,
                ref_data,
            )


def process_proteinfer_results(
    destination: MutableMapping[str, Dict[str, Any]],
    result_file: Path,
    ref_data: ReferenceData,
    cutoff: float,
) -> None:
    with result_file.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            probability = _to_float(row.get("confidence"))
            if probability < cutoff:
                continue
            fasta_id = row["sequence_name"].split()[0]
            label = str(row["predicted_label"])
            description = row.get("description", "")
            if label.startswith("Pf"):
                prediction = {
                    "tool": "proteinfer",
                    "pfam_prediction": label,
                    "pfam_description": description,
                    "probability": probability,
                }
                _append_prediction(destination, fasta_id, prediction)
            elif label.startswith("GO:"):
                replace_obsolete_terms(
                    "proteinfer",
                    fasta_id,
                    probability,
                    [label],
                    [],
                    destination,
                    ref_data,
                )
            elif label.startswith("EC:"):
                replace_obsolete_terms(
                    "proteinfer",
                    fasta_id,
                    probability,
                    [],
                    [label[3:]],
                    destination,
                    ref_data,
                )


def process_protrek_results(
    destination: MutableMapping[str, Dict[str, Any]],
    result_file: Path,
    ref_data: ReferenceData,
    cutoff: float,
) -> None:
    with result_file.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            probability = _to_float(row.get("similarity_score"))
            if probability < cutoff:
                continue
            extra_fields = {
                "uniprot_acc": row.get("target_id") or "",
                "hit_id": row.get("target_id") or "",
            }
            replace_obsolete_terms(
                "protrek",
                row["query_id"],
                probability,
                _split_annotation_field(row.get("GO_terms")),
                _split_annotation_field(row.get("EC_numbers")),
                destination,
                ref_data,
                extra_fields=extra_fields,
            )


def _prediction_key(prediction: Mapping[str, Any]) -> str:
    return json.dumps(prediction, sort_keys=True, default=str)


def _is_ec_ancestor(potential_ancestor: str, term: str) -> bool:
    if not potential_ancestor or not term:
        return False
    ancestor_parts = potential_ancestor.split(".")
    term_parts = term.split(".")
    if len(ancestor_parts) != 4 or len(term_parts) != 4:
        return False
    for ancestor_part, term_part in zip(ancestor_parts, term_parts):
        if ancestor_part == "-":
            return True
        if ancestor_part != term_part:
            return False
    return False


def _filter_predictions(predictions: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    unique_predictions: List[Dict[str, Any]] = []
    seen = set()
    for prediction in predictions:
        key = _prediction_key(prediction)
        if key in seen:
            continue
        seen.add(key)
        unique_predictions.append(prediction)
    return unique_predictions


def map_records_to_original_ids(
    records: Mapping[str, Dict[str, Any]],
    mapping_records: Mapping[str, Dict[str, Any]],
) -> Dict[str, Dict[str, Any]]:
    mapped: Dict[str, Dict[str, Any]] = {}
    for internal_id, record in records.items():
        original_id = mapping_records[internal_id]["original_id"]
        mapped[original_id] = {
            "description": record["description"],
            "protein_length": record["protein_length"],
            "predictions": _filter_predictions(record["predictions"]),
        }
    return mapped


def normalize_raw_tool_outputs(
    mapping_file: Path,
    ref_dir: Path,
    tool_files: Mapping[str, Optional[Path]],
    min_probabilities: Optional[Mapping[str, float]] = None,
) -> Dict[str, Dict[str, Any]]:
    min_probabilities = min_probabilities or {}
    ref_data = load_reference_data(ref_dir)
    mapping_records = load_mapping_records(mapping_file)
    records: Dict[str, Dict[str, Any]] = {
        internal_id: {
            "description": info["description"],
            "protein_length": info["protein_length"],
            "predictions": [],
        }
        for internal_id, info in mapping_records.items()
    }

    if tool_files.get("blast"):
        process_blast_results(records, Path(tool_files["blast"]), ref_data)
    if tool_files.get("foldseek"):
        process_foldseek_results(records, Path(tool_files["foldseek"]), ref_data)
    if tool_files.get("clean"):
        process_clean_results(
            records,
            Path(tool_files["clean"]),
            ref_data,
            float(min_probabilities.get("clean", 0.5)),
        )
    if tool_files.get("deepgose"):
        process_deepgose_results(
            records,
            Path(tool_files["deepgose"]),
            ref_data,
            float(min_probabilities.get("deepgose", 0.5)),
        )
    if tool_files.get("proteinfer"):
        process_proteinfer_results(
            records,
            Path(tool_files["proteinfer"]),
            ref_data,
            float(min_probabilities.get("proteinfer", 0.5)),
        )
    if tool_files.get("protrek"):
        process_protrek_results(
            records,
            Path(tool_files["protrek"]),
            ref_data,
            float(min_probabilities.get("protrek", 0.5)),
        )

    return map_records_to_original_ids(records, mapping_records)


def _to_float(value: Any) -> float:
    if _blank(value):
        return 0.0
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0
