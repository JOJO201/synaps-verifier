#!/usr/bin/env python3

import os
import re
import json
import argparse
from Bio import SeqIO

def map_protein_ids(
    input_fasta: str
) -> None:
    """
    Write a FASTA file where protein IDs are converted to lowercase and all symbols are replaced with '_'.
    Write a JSON file mapping new ids to old ids. {new_protein_id : [old_protein_id, description, seq]}
    For consistency in protein IDs between different tools.

    Parameters
    ----------
    input_fasta : str
        Path to FASTA file with original protein IDs.  
    output_dir : str
        Dir where json file mapping new to old IDs will be written. 

    Returns
    -------
    None
    """

    # Read fasta and write dictionary mapping new protein IDs to original IDs & sequence
    records = list(SeqIO.parse(input_fasta, "fasta"))
    protein_id_dict = {}
    for record in records:
        protein_id_dict[re.sub(r'[^a-zA-Z0-9_]', '_', record.id.lower())] = [record.id, record.description[len(record.id):].strip(), str(record.seq)]
    
    # Write dictionary to json file unless file already exists
    basename = os.path.splitext(os.path.basename(input_fasta))[0]
    output_file = os.path.join(basename + '_protein_ID_map.json')
    if not os.path.isfile(output_file):
        with open(output_file, 'w') as json_file:
            json.dump(protein_id_dict, json_file, indent=2)

        # Write new fasta file using edited protein IDs
        output_fasta = os.path.join(basename + '_newIDs.fasta')
        with open(output_fasta, 'w') as file:
            for key, value in protein_id_dict.items():
                file.write(f">{key} {value[1]}\n")
                file.write(f"{value[2]}\n")

def main():
    parser = argparse.ArgumentParser(description="Re-write protein IDs in a FASTA file to lowercase and replace all symbols with '_' and create a mapping JSON file. Required for consistency between tools.")
    parser.add_argument("-i", "--input_fasta", required=True, help="Path to input FASTA file with original protein IDs.")  
    args = parser.parse_args()
    map_protein_ids(input_fasta = args.input_fasta)

if __name__ == "__main__":
    main()