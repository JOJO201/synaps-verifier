#!/usr/bin/env python3

import pandas as pd
import re
import argparse
from pathlib import Path
import os
import json

def load_foldseek_results(file_path):
    """Load foldseek results and extract uniprot accession no from target ID."""
    results_df = pd.read_csv(file_path, sep="\t", header = 0, skip_blank_lines = True)

    # Extract UniProt accession
    results_df["uniprot_acc"] = results_df["target"].str.split("-").str.get(1)
    
    return results_df

def main():
    
    """Parse command-line arguments for input and output file paths."""
    parser = argparse.ArgumentParser(description="Process foldseek SWISSProt hits and map hits to GO terms, EC numbers, and Rhea IDs.")
    parser.add_argument("-i", "--foldseek_results", required=True, help="Path to foldseek results in tsv format.")
    parser.add_argument("-o", "--output", required=True, help="File path & filename prefix where unfiltered and filtered results will be written in tsv format.")
    parser.add_argument("-r", "--ref_dir", required=True, help="Dir where json files mapping sprot IDs to GO, EC and Rhea numbers are located.")
    parser.add_argument("--min_bit_score", required=False, type=float, help="Optional: Minimum bit score of hits to keep after filtering.")
    parser.add_argument("--min_qtmscore", required=False, type=float, help="Optional: Minimum query sequence coverage of hits to keep after filtering. Between 0-1.")
    parser.add_argument("--min_ttmscore", required=False, type=float, help="Optional: Minimum target sequence coverage of hits to keep after filtering. Between 0-1.")

    args = parser.parse_args()
    ref_dir = Path(args.ref_dir)

    # Load foldseek results
    foldseek_df = load_foldseek_results(args.foldseek_results)

    # Load SProt/annotation mapping files
    with open (f"{ref_dir}/sprot_go_dict.json", "r") as f:
        go_dict = json.load(f)
    with open (f"{ref_dir}/sprot_ec_dict.json", "r") as f:
        ec_dict = json.load(f)
    with open (f"{ref_dir}/sprot_rhea_dict.json", "r") as f:
        rhea_dict = json.load(f)

    # Map extracted data to filtered dataframe
    foldseek_df["GO_terms"] = foldseek_df["uniprot_acc"].map(lambda x: ";".join(go_dict.get(x, [])))
    foldseek_df["EC_numbers"] = foldseek_df["uniprot_acc"].map(lambda x: ";".join(ec_dict.get(x, [])))
    foldseek_df["Rhea_IDs"] = foldseek_df["uniprot_acc"].map(lambda x: rhea_dict.get(x, ""))

    # Save unfiltered results
    unfiltered_output = str(args.output + '_unfiltered.tsv')
    foldseek_df.to_csv(unfiltered_output, sep="\t", index=False)

    # Filter results based on min bit score, query tm-score and target tm-score
    if args.min_bit_score is not None:
        foldseek_df = foldseek_df[foldseek_df['bits'] >= args.min_bit_score]
    if args.min_qtmscore is not None:
        foldseek_df = foldseek_df[foldseek_df['qtmscore'] >= args.min_qtmscore]
    if args.min_ttmscore is not None:
        foldseek_df = foldseek_df[foldseek_df['ttmscore'] >= args.min_ttmscore]
    
    # Save filtered results
    filtered_output = str(args.output + '_filtered.tsv')
    foldseek_df[["query", "uniprot_acc", "bits", "evalue", "prob", "qtmscore", "ttmscore", "GO_terms", "EC_numbers", "Rhea_IDs", "theader", "taxname"]].to_csv(filtered_output, sep="\t", index=False)

    print(f"Results saved to {unfiltered_output} and {filtered_output}.")

if __name__ == "__main__":
    main()