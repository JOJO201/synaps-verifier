#!/usr/bin/env python3

import pandas as pd
import re
import argparse
from pathlib import Path
import os
import json

def main():
    
    """Parse command-line arguments for input and output file paths."""
    parser = argparse.ArgumentParser(description="Process BLAST results and extract GO terms, EC numbers, and Rhea IDs.")
    parser.add_argument("-p", "--protrek_results", required=True, help="Path to BLAST results TSV file.")
    parser.add_argument("-o", "--output", required=True, help="Path to output TSV file.")
    parser.add_argument("-r", "--ref_dir", required=True, help="Dir where json files mapping sprot IDs to GO, EC and Rhea numbers are located.")

    args = parser.parse_args()
    ref_dir = Path(args.ref_dir)
    raw_results = Path(args.protrek_results)
    output_file = Path(args.output)


    # Load protrek results
    results_df = pd.read_csv(raw_results, sep="\t", header = 0, skip_blank_lines = True)

    # Load SProt/annotation mapping files
    with open (f"{ref_dir}/sprot_go_dict.json", "r") as f:
        go_dict = json.load(f)
    with open (f"{ref_dir}/sprot_ec_dict.json", "r") as f:
        ec_dict = json.load(f)
    with open (f"{ref_dir}/sprot_rhea_dict.json", "r") as f:
        rhea_dict = json.load(f)

    # Map extracted data to filtered dataframe
    results_df["GO_terms"] = results_df["target_id"].map(lambda x: ";".join(go_dict.get(x, [])))
    results_df["EC_numbers"] = results_df["target_id"].map(lambda x: ";".join(ec_dict.get(x, [])))
    results_df["Rhea_IDs"] = results_df["target_id"].map(lambda x: rhea_dict.get(x, ""))

    # Save final results
    results_df[["query_id", "rank", "target_id", "similarity_score", "GO_terms", "EC_numbers", "Rhea_IDs"]].to_csv(output_file, sep="\t", index=False)

    print(f"Results saved to {output_file}")

if __name__ == "__main__":
    main()