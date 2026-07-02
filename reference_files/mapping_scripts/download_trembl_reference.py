#!/usr/bin/env python3
"""Download and prepare production TrEMBL assets for SYNAPS web verifier.

This script is intentionally explicit because UniProt TrEMBL is large. It
downloads the FASTA and flat-file annotation, then delegates to
prepare_trembl_reference.py to build:

- BLAST database prefix: <output-root>/blast/uniprot_trembl
- annotation maps: <output-root>/maps/trembl_{go,ec,rhea}_dict.json
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


TREMBL_FASTA_URL = "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_trembl.fasta.gz"
TREMBL_DAT_URL = "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_trembl.dat.gz"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download-root", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--fasta-url", default=TREMBL_FASTA_URL)
    parser.add_argument("--dat-url", default=TREMBL_DAT_URL)
    parser.add_argument("--makeblastdb-bin", default="makeblastdb")
    parser.add_argument("--curl-bin", default="curl")
    parser.add_argument("--skip-download", action="store_true")
    args = parser.parse_args()

    args.download_root.mkdir(parents=True, exist_ok=True)
    fasta_path = args.download_root / "uniprot_trembl.fasta.gz"
    dat_path = args.download_root / "uniprot_trembl.dat.gz"

    if not args.skip_download:
        _download(args.curl_bin, args.fasta_url, fasta_path)
        _download(args.curl_bin, args.dat_url, dat_path)

    if not fasta_path.exists() or not dat_path.exists():
        raise SystemExit(
            "Missing downloaded TrEMBL files. Re-run without --skip-download or provide "
            f"{fasta_path} and {dat_path}."
        )

    prepare_script = Path(__file__).with_name("prepare_trembl_reference.py")
    command = [
        sys.executable,
        str(prepare_script),
        "--fasta",
        str(fasta_path),
        "--uniprot-dat",
        str(dat_path),
        "--output-root",
        str(args.output_root),
        "--makeblastdb-bin",
        args.makeblastdb_bin,
        "--build-blast-db",
    ]
    _run(command)

    print("\nAdd these to .env:")
    print(f'TREMBL_BLAST_DB_PATH="{args.output_root / "blast" / "uniprot_trembl"}"')
    print(f'TREMBL_REF_DIR="{args.output_root / "maps"}"')
    print('TREMBL_DB_LABEL="production"')
    print('ENABLE_TREMBL_API_MAPPING=1')


def _download(curl_bin: str, url: str, output_path: Path) -> None:
    print(f"Downloading {url} -> {output_path}")
    _run([curl_bin, "-L", "-C", "-", "-o", str(output_path), url])


def _run(command: list[str]) -> None:
    completed = subprocess.run(command, check=False)
    if completed.returncode != 0:
        raise SystemExit(f"Command failed ({completed.returncode}): {' '.join(command)}")


if __name__ == "__main__":
    main()
