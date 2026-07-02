#!/usr/bin/env python3
"""Generate TrEMBL accession -> GO / EC / Rhea mapping JSON files.

The web verifier can turn a TrEMBL BLAST hit into usable evidence only if the
hit accession can be mapped back to functional annotations. This script supports
two practical input formats:

1. UniProt flat-file records, e.g. `uniprot_trembl.dat.gz`.
2. A UniProt REST/ID-mapping TSV with accession plus GO/EC/Rhea-like columns.

Outputs:
  trembl_go_dict.json
  trembl_ec_dict.json
  trembl_rhea_dict.json
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
from collections import defaultdict
from pathlib import Path
from typing import Iterable, TextIO


def _open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def parse_uniprot_dat(path: Path) -> tuple[dict[str, list[str]], dict[str, list[str]], dict[str, list[str]]]:
    go_map: dict[str, set[str]] = defaultdict(set)
    ec_map: dict[str, set[str]] = defaultdict(set)
    rhea_map: dict[str, set[str]] = defaultdict(set)
    current_accessions: list[str] = []

    def commit_line(line: str) -> None:
        if not current_accessions:
            return
        primary = current_accessions[0]
        if line.startswith("DR   GO;"):
            match = re.search(r"GO;\s*(GO:\d+);", line)
            if match:
                go_map[primary].add(match.group(1))
        elif line.startswith("DR   Rhea;"):
            for value in re.findall(r"RHEA:(\d+)", line):
                rhea_map[primary].add(value)
        elif line.startswith("DE   "):
            for value in re.findall(r"EC=([\d.-]+\.[\d.-]+\.[\d.-]+\.[\d.-]+)", line):
                ec_map[primary].add(value.rstrip(";"))

    with _open_text(path) as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if line.startswith("AC   "):
                values = [
                    value.strip()
                    for value in line[5:].split(";")
                    if value.strip()
                ]
                if not current_accessions:
                    current_accessions.extend(values)
                else:
                    current_accessions.extend(values)
            elif line.startswith("DR   ") or line.startswith("DE   "):
                commit_line(line)
            elif line.startswith("//"):
                current_accessions = []

    return _sets_to_lists(go_map), _sets_to_lists(ec_map), _sets_to_lists(rhea_map)


def parse_annotation_tsv(path: Path) -> tuple[dict[str, list[str]], dict[str, list[str]], dict[str, list[str]]]:
    go_map: dict[str, set[str]] = defaultdict(set)
    ec_map: dict[str, set[str]] = defaultdict(set)
    rhea_map: dict[str, set[str]] = defaultdict(set)
    with _open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            return {}, {}, {}
        for row in reader:
            accession = _first_present(row, ["Entry", "accession", "Accession", "uniprot_acc", "From", "To"])
            if not accession:
                continue
            for value in _terms_from_columns(row, ["Gene Ontology IDs", "GO", "GO_terms", "go_id", "go"]):
                if re.fullmatch(r"GO:\d+", value):
                    go_map[accession].add(value)
            for value in _terms_from_columns(row, ["EC number", "EC", "EC_numbers", "ec", "ec_number"]):
                if re.fullmatch(r"[\d.-]+\.[\d.-]+\.[\d.-]+\.[\d.-]+", value):
                    ec_map[accession].add(value)
            for value in _terms_from_columns(row, ["Rhea ID", "Rhea", "Rhea_IDs", "rhea", "rhea_id"]):
                for rhea in re.findall(r"(?:RHEA:)?(\d+)", value):
                    rhea_map[accession].add(rhea)
    return _sets_to_lists(go_map), _sets_to_lists(ec_map), _sets_to_lists(rhea_map)


def _first_present(row: dict[str, str], names: Iterable[str]) -> str:
    for name in names:
        value = row.get(name)
        if value:
            return value.strip()
    return ""


def _terms_from_columns(row: dict[str, str], names: Iterable[str]) -> list[str]:
    values: list[str] = []
    for name in names:
        raw = row.get(name)
        if not raw:
            continue
        values.extend(
            item.strip()
            for item in re.split(r"[;,]", raw)
            if item.strip()
        )
    return values


def _sets_to_lists(mapping: dict[str, set[str]]) -> dict[str, list[str]]:
    return {key: sorted(values) for key, values in sorted(mapping.items()) if values}


def _merge_maps(*maps: dict[str, list[str]]) -> dict[str, list[str]]:
    merged: dict[str, set[str]] = defaultdict(set)
    for mapping in maps:
        for accession, values in mapping.items():
            merged[accession].update(values)
    return _sets_to_lists(merged)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--uniprot-dat", type=Path, help="Path to uniprot_trembl.dat or .dat.gz")
    parser.add_argument("--annotation-tsv", type=Path, help="Path to UniProt TSV with accession/GO/EC/Rhea columns")
    parser.add_argument("-o", "--output-dir", type=Path, required=True)
    args = parser.parse_args()

    if not args.uniprot_dat and not args.annotation_tsv:
        raise SystemExit("Provide --uniprot-dat, --annotation-tsv, or both.")

    go_maps: list[dict[str, list[str]]] = []
    ec_maps: list[dict[str, list[str]]] = []
    rhea_maps: list[dict[str, list[str]]] = []
    if args.uniprot_dat:
        go_map, ec_map, rhea_map = parse_uniprot_dat(args.uniprot_dat)
        go_maps.append(go_map)
        ec_maps.append(ec_map)
        rhea_maps.append(rhea_map)
    if args.annotation_tsv:
        go_map, ec_map, rhea_map = parse_annotation_tsv(args.annotation_tsv)
        go_maps.append(go_map)
        ec_maps.append(ec_map)
        rhea_maps.append(rhea_map)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    outputs = {
        "trembl_go_dict.json": _merge_maps(*go_maps),
        "trembl_ec_dict.json": _merge_maps(*ec_maps),
        "trembl_rhea_dict.json": _merge_maps(*rhea_maps),
    }
    for filename, payload in outputs.items():
        (args.output_dir / filename).write_text(json.dumps(payload, sort_keys=True))
        print(f"Wrote {filename}: {len(payload)} accession(s)")


if __name__ == "__main__":
    main()
