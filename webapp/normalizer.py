from __future__ import annotations

import ast
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional

from .config import MAX_PROTEINS_PER_JOB
from .schemas import ProteinPacket


BIN_DIR = Path(__file__).resolve().parents[1] / "bin"
if str(BIN_DIR) not in sys.path:
    sys.path.append(str(BIN_DIR))

from annotation_processing_lib import normalize_raw_tool_outputs  # noqa: E402


GENERIC_ACTIVITY_TERMS = {
    "binding",
    "protein binding",
    "metal ion binding",
}


def load_compiled_annotations(
    compiled_json: Path,
    selected_tools: Iterable[str],
    enzyme_ids_path: Optional[Path] = None,
) -> Dict[str, Dict[str, Any]]:
    selected = set(selected_tools)
    data = _load_compiled_or_validation_payload(compiled_json)
    if enzyme_ids_path and enzyme_ids_path.exists():
        allowed = {
            line.strip() for line in enzyme_ids_path.read_text().splitlines() if line.strip()
        }
        data = {protein_id: record for protein_id, record in data.items() if protein_id in allowed}

    filtered: Dict[str, Dict[str, Any]] = {}
    for protein_id, record in data.items():
        predictions = [
            prediction
            for prediction in record.get("predictions", [])
            if prediction.get("tool") in selected
        ]
        filtered[protein_id] = {
            "description": record.get("description", ""),
            "protein_length": record.get("protein_length", 0),
            "predictions": predictions,
            "input_metadata": record.get("input_metadata", {}),
        }
    return filtered


def _load_compiled_or_validation_payload(path: Path) -> Dict[str, Dict[str, Any]]:
    text = path.read_text()
    try:
        payload = json.loads(text)
    except json.JSONDecodeError:
        return _load_validation_tsv(path)
    if not isinstance(payload, dict):
        raise ValueError("Compiled annotations JSON must be a protein_id keyed object.")
    return payload


def _load_validation_tsv(path: Path) -> Dict[str, Dict[str, Any]]:
    delimiter = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter=delimiter))
    if not rows:
        raise ValueError("Validation TSV is empty.")
    if "SYNAPS Result" not in rows[0]:
        raise ValueError(
            "Non-JSON compiled input must contain a 'SYNAPS Result' column."
        )

    records: Dict[str, Dict[str, Any]] = {}
    for index, row in enumerate(rows, start=2):
        protein_id = (
            row.get("ORF ID")
            or row.get("protein_id")
            or row.get("Protein ID")
            or row.get("id")
            or ""
        ).strip()
        if not protein_id:
            raise ValueError(f"Validation TSV row {index} is missing an ORF/protein ID.")
        try:
            record = ast.literal_eval(row.get("SYNAPS Result", ""))
        except (SyntaxError, ValueError) as exc:
            raise ValueError(
                f"Could not parse SYNAPS Result for {protein_id}: {exc}"
            ) from exc
        if not isinstance(record, dict):
            raise ValueError(f"SYNAPS Result for {protein_id} must be a dictionary.")

        metadata = {
            "source_format": "synaps_validation_tsv",
            "orf_id": protein_id,
            "input_description": row.get("Description", ""),
            "input_name": row.get("Name", ""),
            "essentiality_call": row.get("Final Call", ""),
        }
        records[protein_id] = {
            "description": record.get("description") or row.get("Description", ""),
            "protein_length": record.get("protein_length", 0),
            "predictions": record.get("predictions", []),
            "input_metadata": metadata,
        }
    return records


def normalize_inputs(
    *,
    selected_tools: List[str],
    ref_dir: Path,
    compiled_json: Optional[Path] = None,
    mapping_file: Optional[Path] = None,
    enzyme_ids_path: Optional[Path] = None,
    tool_files: Optional[Mapping[str, Optional[Path]]] = None,
    min_probabilities: Optional[Mapping[str, float]] = None,
) -> Dict[str, Dict[str, Any]]:
    if not selected_tools:
        raise ValueError("At least one tool must be selected.")

    if compiled_json:
        records = load_compiled_annotations(compiled_json, selected_tools, enzyme_ids_path)
    else:
        if not mapping_file:
            raise ValueError("mapping_file is required when compiled_json is not provided.")
        if not tool_files:
            raise ValueError("At least one raw tool file must be provided.")
        active_files = {
            tool: path for tool, path in (tool_files or {}).items() if tool in selected_tools and path
        }
        missing_selected = [tool for tool in selected_tools if tool not in active_files]
        if missing_selected:
            raise ValueError(
                f"Missing files for selected tools: {', '.join(sorted(missing_selected))}"
            )
        records = normalize_raw_tool_outputs(
            mapping_file=Path(mapping_file),
            ref_dir=Path(ref_dir),
            tool_files=active_files,
            min_probabilities=min_probabilities,
        )
        if enzyme_ids_path and Path(enzyme_ids_path).exists():
            allowed = {
                line.strip()
                for line in Path(enzyme_ids_path).read_text().splitlines()
                if line.strip()
            }
            records = {
                protein_id: record
                for protein_id, record in records.items()
                if protein_id in allowed
            }

    if len(records) > MAX_PROTEINS_PER_JOB:
        raise ValueError(
            f"Job has {len(records)} proteins, which exceeds MAX_PROTEINS_PER_JOB={MAX_PROTEINS_PER_JOB}."
        )
    return records


def build_candidates(protein_record: Mapping[str, Any]) -> List[str]:
    full_ec: set[str] = set()
    partial_ec: set[str] = set()
    catalytic_signal = False

    for prediction in protein_record.get("predictions", []):
        ec_value = prediction.get("EC_ID")
        ec_values = ec_value if isinstance(ec_value, list) else ([ec_value] if ec_value else [])
        for ec_id in ec_values:
            if not ec_id or ec_id == "0.0.0.0":
                continue
            if "-" in ec_id:
                partial_ec.add(ec_id)
            else:
                full_ec.add(ec_id)
        if _is_catalytic_prediction(prediction):
            catalytic_signal = True

    candidates: List[str] = sorted(full_ec) + sorted(partial_ec)
    if not candidates and catalytic_signal:
        candidates.append("enzyme_unspecified")
    candidates.append("not_an_enzyme")
    return candidates


def summarize_predictions(predictions: List[Mapping[str, Any]]) -> List[Dict[str, Any]]:
    grouped: Dict[str, List[Mapping[str, Any]]] = defaultdict(list)
    for prediction in predictions:
        grouped[prediction.get("tool", "unknown")].append(prediction)

    summaries: List[Dict[str, Any]] = []
    for tool, tool_predictions in grouped.items():
        top_prediction = _choose_top_prediction(tool_predictions)
        summaries.append(
            {
                "tool": tool,
                "count": len(tool_predictions),
                "prediction_count": len(tool_predictions),
                "top_call": _prediction_label(top_prediction),
                "top_prediction_type": _prediction_type(top_prediction),
                "summary_metrics": _summary_metrics(top_prediction),
                "top_go_terms": _top_go_terms(tool_predictions),
                "top_ec_terms": _top_ec_terms(tool_predictions),
                "top_pfam_terms": _top_pfam_terms(tool_predictions),
                "evidence_excerpt": _evidence_excerpt(tool, top_prediction),
                "predictions": tool_predictions,
            }
        )
    return sorted(summaries, key=lambda item: item["tool"])


def build_packets(
    records: Mapping[str, Mapping[str, Any]],
    selected_tools: List[str],
    species: str = "",
) -> List[ProteinPacket]:
    packets: List[ProteinPacket] = []
    for protein_id, record in sorted(records.items()):
        summaries = summarize_predictions(record.get("predictions", []))
        packets.append(
            ProteinPacket(
                protein_id=protein_id,
                species=species,
                description=record.get("description", ""),
                protein_length=int(record.get("protein_length", 0)),
                selected_tools=selected_tools,
                candidate_calls=build_candidates(record),
                tool_predictions={summary["tool"]: summary["predictions"] for summary in summaries},
                tool_summaries=summaries,
                input_metadata=dict(record.get("input_metadata", {})),
            )
        )
    return packets


def _prediction_label(prediction: Mapping[str, Any]) -> str:
    if not prediction:
        return "no_signal"
    ec_value = prediction.get("EC_ID")
    if isinstance(ec_value, list):
        if ec_value:
            return str(ec_value[0])
    elif ec_value:
        return str(ec_value)
    if prediction.get("GO_term"):
        return f"{prediction.get('GO_term')} ({prediction.get('GO_name', 'GO')})"
    if prediction.get("pfam_prediction"):
        return str(prediction["pfam_prediction"])
    return prediction.get("tool", "unknown")


def _summary_metrics(prediction: Mapping[str, Any]) -> Dict[str, Any]:
    metric_keys = [
        "probability",
        "evalue",
        "pident",
        "qcovs",
        "bitscore",
        "bits",
        "qtmscore",
        "ttmscore",
    ]
    return {key: prediction[key] for key in metric_keys if key in prediction}


def _prediction_type(prediction: Mapping[str, Any]) -> str:
    if not prediction:
        return "no_signal"
    ec_value = prediction.get("EC_ID")
    ec_values = ec_value if isinstance(ec_value, list) else ([ec_value] if ec_value else [])
    if any("-" not in str(value) for value in ec_values):
        return "full_ec"
    if any("-" in str(value) for value in ec_values):
        return "partial_ec"
    if prediction.get("GO_term"):
        return "go_term"
    if prediction.get("pfam_prediction"):
        return "pfam"
    return "other"


def _top_go_terms(predictions: List[Mapping[str, Any]], limit: int = 3) -> List[str]:
    values: List[str] = []
    for prediction in predictions:
        go_term = prediction.get("GO_term")
        go_name = prediction.get("GO_name")
        if not go_term and not go_name:
            continue
        label = str(go_term) if go_term else str(go_name)
        if go_name and go_term:
            label = f"{go_term} ({go_name})"
        if label not in values:
            values.append(label)
        if len(values) >= limit:
            break
    return values


def _top_ec_terms(predictions: List[Mapping[str, Any]], limit: int = 3) -> List[str]:
    values: List[str] = []
    for prediction in predictions:
        ec_value = prediction.get("EC_ID")
        ec_values = ec_value if isinstance(ec_value, list) else ([ec_value] if ec_value else [])
        for ec_id in ec_values:
            ec_label = str(ec_id)
            if ec_label not in values:
                values.append(ec_label)
            if len(values) >= limit:
                return values
    return values


def _top_pfam_terms(predictions: List[Mapping[str, Any]], limit: int = 3) -> List[str]:
    values: List[str] = []
    for prediction in predictions:
        pfam_label = prediction.get("pfam_prediction")
        pfam_description = prediction.get("pfam_description")
        if not pfam_label and not pfam_description:
            continue
        label = str(pfam_label or pfam_description)
        if pfam_label and pfam_description:
            label = f"{pfam_label} ({pfam_description})"
        if label not in values:
            values.append(label)
        if len(values) >= limit:
            break
    return values


def _evidence_excerpt(tool: str, prediction: Mapping[str, Any]) -> str:
    if not prediction:
        return f"{tool} did not produce a usable signal."

    label = _prediction_label(prediction)
    metrics = _summary_metrics(prediction)
    fragments: List[str] = []
    if "pident" in metrics:
        fragments.append(f"{metrics['pident']}% identity")
    if "qcovs" in metrics:
        fragments.append(f"{metrics['qcovs']}% coverage")
    if "evalue" in metrics:
        fragments.append(f"evalue {metrics['evalue']}")
    if "qtmscore" in metrics:
        fragments.append(f"qTM {metrics['qtmscore']}")
    if "ttmscore" in metrics:
        fragments.append(f"tTM {metrics['ttmscore']}")
    if "probability" in metrics:
        fragments.append(f"probability {metrics['probability']}")

    if fragments:
        return f"{tool} top evidence: {label} with {', '.join(fragments)}."
    return f"{tool} top evidence: {label}."


def _choose_top_prediction(predictions: List[Mapping[str, Any]]) -> Mapping[str, Any]:
    def score(prediction: Mapping[str, Any]) -> tuple:
        ec_value = prediction.get("EC_ID")
        ec_values = ec_value if isinstance(ec_value, list) else ([ec_value] if ec_value else [])
        has_full = any("-" not in value for value in ec_values)
        has_partial = any("-" in value for value in ec_values)
        probability = float(prediction.get("probability", 0) or 0)
        bits = float(prediction.get("bitscore", prediction.get("bits", 0)) or 0)
        coverage = float(prediction.get("qcovs", 0) or 0)
        identity = float(prediction.get("pident", 0) or 0)
        structural = float(prediction.get("qtmscore", 0) or 0) + float(
            prediction.get("ttmscore", 0) or 0
        )
        catalytic = 1 if _is_catalytic_prediction(prediction) else 0
        return (
            1 if has_full else 0,
            1 if has_partial else 0,
            catalytic,
            probability,
            structural,
            bits,
            coverage,
            identity,
        )

    return max(predictions, key=score) if predictions else {}


def _is_catalytic_prediction(prediction: Mapping[str, Any]) -> bool:
    if prediction.get("EC_ID"):
        return True
    go_name = str(prediction.get("GO_name", "")).lower()
    if not go_name or go_name in GENERIC_ACTIVITY_TERMS:
        return False
    catalytic_markers = [
        "activity",
        "hydrolase",
        "transferase",
        "lyase",
        "ligase",
        "isomerase",
        "oxidoreductase",
        "endonuclease",
        "exonuclease",
        "nuclease",
        "kinase",
        "phosphatase",
        "protease",
        "peptidase",
        "polymerase",
        "synthase",
        "synthetase",
        "carboxylase",
        "dehydrogenase",
        "oxidase",
        "reductase",
        "catalytic",
    ]
    return any(marker in go_name for marker in catalytic_markers)
