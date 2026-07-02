#!/usr/bin/env python3

import os
import pathlib
from Bio import SeqIO
import argparse

def write_boltz_input_files(fasta_path: dict, msa_dir: str, output_dir: str) -> None:
    # Create output directory if it doesn't exist
    os.makedirs(output_dir, exist_ok=True)
    msa_dir = pathlib.Path(msa_dir)
    # Read fasta file
    seq_dict = {
        record.id: str(record.seq)
        for record in SeqIO.parse(fasta_path, "fasta")
    }
    # Write boltz input files in yaml format
    for id, seq in seq_dict.items():
        out_path = os.path.join(output_dir, id + ".yaml")
        msa_path = os.path.join(msa_dir, id + ".a3m")
        with open(out_path, "w", encoding="utf-8") as f:
            f.write(f"version: 1\n")
            f.write(f"sequences:\n")
            f.write(f"  - protein:\n")
            f.write(f"      id: [A]\n")
            f.write(f"      sequence: {seq}\n")
            f.write(f"      msa: {msa_path}\n")

def main():
    parser = argparse.ArgumentParser(description="Write yaml files for boltz given .")
    parser.add_argument('--fasta_file', required=True, type=str, help="Path to fasta file.")
    parser.add_argument('--msa_dir', required=True, type=str, help="Dir containing msas in a3m format.")
    parser.add_argument('--output_dir', required=True, type=str, help="Dir where boltz yaml files will be written.")

    args = parser.parse_args()

    write_boltz_input_files(fasta_path = args.fasta_file, msa_dir = args.msa_dir, output_dir = args.output_dir)

if __name__ == "__main__":
    main()
