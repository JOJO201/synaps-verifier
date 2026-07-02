#!/usr/bin/env python3

import pandas as pd
import re
import argparse
from pathlib import Path
import os
import json

def load_blast_results(file_path):
    blast_cols = ["qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", 
                  "qcovs", "qcovhsp", "evalue", "bitscore"]
    blast_df = pd.read_csv(file_path, sep="\t", names=blast_cols)

    # Extract UniProt accession (e.g., sp|Q4ZUG1|... or tr|A0A...|... -> accession)
    blast_df["uniprot_acc"] = blast_df["sseqid"].str.extract(r"(?:sp|tr)\|([^|]+)\|")
    blast_df["uniprot_acc"] = blast_df["uniprot_acc"].fillna(blast_df["sseqid"])
    
    return blast_df

def main():
    
    """Parse command-line arguments for input and output file paths."""
    parser = argparse.ArgumentParser(description="Process BLAST results and extract GO terms, EC numbers, and Rhea IDs.")
    parser.add_argument("-b", "--blast_results", required=True, help="Path to BLAST results TSV file.")
    parser.add_argument("-o", "--output", required=True, help="Path to output TSV file.")
    parser.add_argument("-r", "--ref_dir", required=True, help="Dir where json files mapping sprot IDs to GO, EC and Rhea numbers are located.")
    parser.add_argument("--map-prefix", default="sprot", help="Annotation map prefix, e.g. sprot or trembl.")

    args = parser.parse_args()
    ref_dir = Path(args.ref_dir)


    # Load blast results
    filtered_df = load_blast_results(args.blast_results)

    # Load SProt/annotation mapping files
    prefix = args.map_prefix
    with open (f"{ref_dir}/{prefix}_go_dict.json", "r") as f:
        go_dict = json.load(f)
    with open (f"{ref_dir}/{prefix}_ec_dict.json", "r") as f:
        ec_dict = json.load(f)
    with open (f"{ref_dir}/{prefix}_rhea_dict.json", "r") as f:
        rhea_dict = json.load(f)

    # Map extracted data to filtered dataframe
    filtered_df["GO_terms"] = filtered_df["uniprot_acc"].map(lambda x: ";".join(go_dict.get(x, [])))
    filtered_df["EC_numbers"] = filtered_df["uniprot_acc"].map(lambda x: ";".join(ec_dict.get(x, [])))
    filtered_df["Rhea_IDs"] = filtered_df["uniprot_acc"].map(lambda x: rhea_dict.get(x, ""))

    # Save final results
    filtered_df[["qseqid", "uniprot_acc", "pident", "qcovs", "evalue", "bitscore", "GO_terms", "EC_numbers", "Rhea_IDs"]].to_csv(args.output, sep="\t", index=False)

    print(f"Filtered results saved to {args.output}")

if __name__ == "__main__":
    main()
