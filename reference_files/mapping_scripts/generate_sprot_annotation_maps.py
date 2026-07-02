import re
import argparse
import json
from pathlib import Path
import os
import pandas as pd

def extract_go_terms(uniprot_file):
    """Extract GO terms from the UniProt 'uniprot_sprot.dat' file."""
    go_dict = {}
    with open(uniprot_file, "r") as f:
        current_acc = None
        for line in f:
            if line.startswith("AC   "):  # Extract accession number
                match = re.search(r"AC   (\w+);", line)
                if match:
                    current_acc = match.group(1)
                    go_dict[current_acc] = []
            elif line.startswith("DR   GO;"):  # Extract GO terms
                match = re.search(r"GO; (GO:\d+);", line)
                if match and current_acc:
                    go_dict[current_acc].append(match.group(1))

    return go_dict

def extract_ec_numbers(enzyme_file):
    """Extract EC numbers from the enzyme.dat file."""
    ec_dict = {}
    with open(enzyme_file, "r") as f:
        current_ec = None
        for line in f:
            if line.startswith("ID   "):  # Extract EC number
                current_ec = line.split()[1].strip()
            elif line.startswith("DR   "):  # Extract related UniProt accessions
                accessions = re.findall(r"(\w+),", line)
                for acc in accessions:
                    if acc not in ec_dict:
                        ec_dict[acc] = []
                    ec_dict[acc].append(current_ec)

    return ec_dict

def extract_rhea_ids(rhea_file):
    """Extract Rhea IDs from the rhea2uniprot_sprot.tsv file."""
    rhea_df = pd.read_csv(rhea_file, sep="\t", usecols=[0, 3], names=["RHEA_ID", "uniprot_acc"])
    
    # Aggregate Rhea IDs for each UniProt accession
    rhea_dict = rhea_df.groupby("uniprot_acc")["RHEA_ID"].apply(lambda x: ";".join(map(str, x))).to_dict()
    
    return rhea_dict

def main():
    parser = argparse.ArgumentParser(description="Generate mapping files linking SWISSProt IDs to GO, EC and Rhea numbers.")
    parser.add_argument("-u", "--uniprot", required=True, help="Path to UniProt 'uniprot_sprot.dat' file.")
    parser.add_argument("-e", "--enzyme", required=True, help="Path to enzyme.dat file.")
    parser.add_argument("-r", "--rhea", required=True, help="Path to rhea2uniprot_sprot.tsv file.")
    parser.add_argument("-o", "--output_dir", required=True, help="Dir where mapping files will be saved.")

    args = parser.parse_args()
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Generate mapping dicts
    go_dict = extract_go_terms(args.uniprot)
    ec_dict = extract_ec_numbers(args.enzyme)
    rhea_dict = extract_rhea_ids(args.rhea)

    # Save files 
    with open(os.path.join(output_dir,'sprot_go_dict.json'), 'w') as json_file:
        json.dump(go_dict, json_file)
    with open(os.path.join(output_dir,'sprot_ec_dict.json'), 'w') as json_file:
        json.dump(ec_dict, json_file)
    with open(os.path.join(output_dir,'sprot_rhea_dict.json'), 'w') as json_file:
        json.dump(rhea_dict, json_file)

if __name__ == "__main__":
    main()