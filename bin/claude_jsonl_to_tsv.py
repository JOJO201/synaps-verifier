#!/usr/bin/env python3
import argparse
import csv
import json
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

def extract_output_fields(record: dict) -> Optional[dict]:
    content_items = (
        record.get("result", {})
        .get("message", {})
        .get("content", [])
    )
    for item in content_items:
        if isinstance(item, dict) and isinstance(item.get("input"), dict):
            return item["input"]
    return None

def normalize_value(value) -> str:
    if value is None:
        return ""
    if isinstance(value, (dict, list)):
        return json.dumps(value, ensure_ascii=True, sort_keys=True)
    return str(value)


def load_rows(jsonl_path: Path, protein_id_map_path: Path) -> Tuple[List[str], List[Dict[str, str]]]:
    headers: List[str] = []
    seen_headers: Set[str] = set()
    rows: List[Dict[str, str]] = []

    with protein_id_map_path.open("r", encoding="utf-8") as handle:
        protein_id_map = json.load(handle)

    with jsonl_path.open("r", encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue

            record = json.loads(line)
            custom_id = record.get("custom_id")
            if custom_id is None:
                raise ValueError(f"Line {line_number}: missing custom_id.")

            protein_id = protein_id_map[custom_id]

            claude_outputs = extract_output_fields(record)
            if claude_outputs is None:
                print(f"Skipping custom_id with no tool input: {custom_id}")
                continue

            row = {"Protein ID": str(protein_id)}

            for key, value in claude_outputs.items():
                if key not in seen_headers:
                    headers.append(key)
                    seen_headers.add(key)
                row[key] = normalize_value(value)

            rows.append(row)

    return headers, rows


def write_tsv(output_path: Path, input_headers: List[str], rows: List[Dict[str, str]]) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ["Protein ID", *input_headers]

    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def main():
    parser = argparse.ArgumentParser(description=("Convert a Claude batch request JSONL file into tsv format with one column per output field."))
    parser.add_argument("--claude_jsonl_file", type=Path, help="Path to the JSONL file to extract Claude output from.")
    parser.add_argument("--protein_id_map", type=Path, help="Path to the json file mapping claude protein ids to original protein ids.")
    parser.add_argument("--jobname", type=Path, help="Jobname used to name output files.")
    parser.add_argument("--output_dir", type=Path, default='.', help=("Directory for output TSV files. Defaults to current working directory."))
    
    args = parser.parse_args()

    jobname = args.jobname
    jsonl_path = args.claude_jsonl_file.resolve()
    protein_id_map_path = args.protein_id_map.resolve()
    output_dir = (args.output_dir).resolve()

    input_headers, rows = load_rows(jsonl_path, protein_id_map_path)
    compact_headers = [ header for header in input_headers if "reasoning" not in header.lower() ]

    write_tsv(output_dir / f"{jobname}_claude_out_extended.tsv", input_headers, rows)
    write_tsv(output_dir / f"{jobname}_claude_out_no_reasoning.tsv", compact_headers, rows)

if __name__ == "__main__":
    main()
