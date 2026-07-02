#!/usr/bin/env python3

import argparse
import os
from typing import Dict
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

def fasta_to_dict(
    fasta_file: str
) -> Dict:
    seq_dict = {
        record.id: str(record.seq)
        for record in SeqIO.parse(fasta_file, "fasta")
    }

    return seq_dict

def split_fasta_dict(
    seq_dict: Dict[str, str],
    seqs_per_dict: int
) -> list[Dict[str, str]]:
    """
    Split a dictionary of protein sequences into a list of smaller dictionaries each containing the specified number of sequences.

    Parameters
    ----------
    seq_dict: dict
        Dictionary of sequences.
    seqs_per_file: 
        Maximum number of protein sequences per file.

    Returns
    -------
    list[Dict[str, str]]
        A list of smaller protein sequence dictionaries, each containing up to the specified number of sequences.
    """
    seq_items = list(seq_dict.items())
    seq_dict_list = [
        dict(seq_items[i:i + seqs_per_dict])
        for i in range(0, len(seq_items), seqs_per_dict)
    ]

    return seq_dict_list

def write_fasta_from_dict(
    seq_dict: Dict,
    out_file: str
) -> None:
    """
    Write a FASTA file from a dictionary of sequences.

    Parameters
    ----------
    seq_dict : dict
        A python dictionary of sequences in the format {id: sequence} 
    output_filename : str
        File where FASTA file will be written to. 

    Returns
    -------
    None
    """

    records = [
        SeqRecord(Seq(seq), id=seq_id, description="")
        for seq_id, seq in seq_dict.items()
    ]
    SeqIO.write(records, out_file, "fasta")

def main():
    parser = argparse.ArgumentParser(description="Split a FASTA file into multiple smaller FASTA files with a specified number of sequences per file.")
    parser.add_argument("-i", "--input", required=True, help="Path to input FASTA file.")  
    parser.add_argument("-n", "--seqs_per_file", type=int, default=1000, help="Number of sequences per output FASTA file. Default is 1000.")
    args = parser.parse_args()

    seq_dict = fasta_to_dict(args.input)
    seq_dict_list = split_fasta_dict(seq_dict, args.seqs_per_file)

    for i, sub_dict in enumerate(seq_dict_list):
        out_file = f"{os.path.splitext(args.input)[0]}_part{i+1}.fasta"
        write_fasta_from_dict(sub_dict, out_file)

if __name__ == "__main__":
    main()