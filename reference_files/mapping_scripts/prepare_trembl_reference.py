#!/usr/bin/env python3
"""Prepare production TrEMBL reference assets for the web verifier.

This script intentionally does not download UniProt files by default. Provide a
local TrEMBL FASTA and either a UniProt flat file or annotation TSV, then it can:

1. Build a BLAST database for TrEMBL hits.
2. Generate accession -> GO / EC / Rhea maps used by the follow-up verifier.

Example:
  python reference_files/mapping_scripts/prepare_trembl_reference.py \
    --fasta downloads/uniprot_trembl.fasta.gz \
    --uniprot-dat downloads/uniprot_trembl.dat.gz \
    --output-root reference_files/production/trembl \
    --build-blast-db
"""

from __future__ import annotations

import argparse
import gzip
import shutil
import subprocess
from pathlib import Path

from generate_trembl_annotation_maps import (
    parse_annotation_tsv,
    parse_uniprot_dat,
    _merge_maps,
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", type=Path, required=True, help="TrEMBL FASTA or FASTA.gz")
    parser.add_argument("--uniprot-dat", type=Path, help="UniProt TrEMBL .dat or .dat.gz")
    parser.add_argument("--annotation-tsv", type=Path, help="UniProt annotation TSV")
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--makeblastdb-bin", default="makeblastdb")
    parser.add_argument("--build-blast-db", action="store_true")
    args = parser.parse_args()

    if not args.fasta.exists():
        raise SystemExit(f"FASTA not found: {args.fasta}")
    if not args.uniprot_dat and not args.annotation_tsv:
        raise SystemExit("Provide --uniprot-dat and/or --annotation-tsv for accession maps.")

    fasta_dir = args.output_root / "blast"
    map_dir = args.output_root / "maps"
    fasta_dir.mkdir(parents=True, exist_ok=True)
    map_dir.mkdir(parents=True, exist_ok=True)

    fasta_path = fasta_dir / "uniprot_trembl.fasta"
    _copy_or_decompress_fasta(args.fasta, fasta_path)
    if args.build_blast_db:
        _build_blast_db(args.makeblastdb_bin, fasta_path, fasta_dir / "uniprot_trembl")

    go_maps = []
    ec_maps = []
    rhea_maps = []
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

    outputs = {
        "trembl_go_dict.json": _merge_maps(*go_maps),
        "trembl_ec_dict.json": _merge_maps(*ec_maps),
        "trembl_rhea_dict.json": _merge_maps(*rhea_maps),
    }
    for filename, payload in outputs.items():
        path = map_dir / filename
        path.write_text(__import__("json").dumps(payload, sort_keys=True))
        print(f"Wrote {path}: {len(payload)} accession(s)")

    print("\nConfigure the web verifier with:")
    print(f"  TREMBL_BLAST_DB_PATH={fasta_dir / 'uniprot_trembl'}")
    print(f"  TREMBL_REF_DIR={map_dir}")
    print("  TREMBL_DB_LABEL=production")


def _copy_or_decompress_fasta(source: Path, destination: Path) -> None:
    if source.suffix == ".gz":
        with gzip.open(source, "rb") as src, destination.open("wb") as dst:
            shutil.copyfileobj(src, dst)
    else:
        shutil.copy2(source, destination)


def _build_blast_db(makeblastdb_bin: str, fasta_path: Path, output_prefix: Path) -> None:
    command = [
        makeblastdb_bin,
        "-in",
        str(fasta_path),
        "-dbtype",
        "prot",
        "-parse_seqids",
        "-out",
        str(output_prefix),
    ]
    completed = subprocess.run(
        command,
        check=False,
        capture_output=True,
        text=True,
        timeout=3600,
    )
    if completed.returncode != 0:
        raise SystemExit(
            "makeblastdb failed:\n"
            + completed.stdout[-1200:]
            + completed.stderr[-1200:]
        )
    print(f"Built BLAST DB: {output_prefix}")


if __name__ == "__main__":
    main()
