#!/usr/bin/env python3

from typing import Union, Dict
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
import argparse

def fasta_to_dict(
    fasta_file: str
) -> Dict:
    seq_dict = {
        record.id: str(record.seq)
        for record in SeqIO.parse(fasta_file, "fasta")
    }

    return seq_dict

def dict_to_fasta(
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

def filter_seq_by_len(
    input_data: Union[str, Dict[str, str]],
    max_length: int 
) -> Dict[str, str]:
    """
    Filter protein sequences by maximum length from either:
    - a FASTA file (given by its path)
    - a Python dictionary {id: sequence}
    If max_length is None, returns an unfiltered dictionary of sequences.

    Parameters
    ----------
    input_data : str or dict
        Path to a FASTA file or a dictionary of sequences.
    max_length : int
        Maximum length of protein sequences to keep.

    Returns
    -------
    Dict[str, str]
        Dictionary of filtered sequences with lengths <= max_length.
    """

    # Read input
    if isinstance(input_data, str):
        seq_dict = {
            record.id: str(record.seq)
            for record in SeqIO.parse(input_data, "fasta")
        }
    elif isinstance(input_data, dict):
        seq_dict = input_data
    else:
        raise TypeError("input_data must be a FASTA file path or a dictionary in the format id: sequence.")

    # Return unfiltered dictionary if max length is None
    if max_length is None:
        return seq_dict
    else:
        # Filter out sequences above the max length
        filtered_dict = {
            seq_id: seq for seq_id, seq in seq_dict.items()
            if len(seq) <= max_length
        }
        return filtered_dict
    
def filter_seq_by_res_id(
    input_data: Union[str, Dict[str, str]],
    invalid_residues: str 
) -> Dict[str, str]:
    """
    Filter out protein sequences containing the specified one letter residue codes:
    - a FASTA file (given by its path)
    - a Python dictionary {id: sequence}
    If invalid_residues is None, returns an unfiltered dictionary of sequences.

    Parameters
    ----------
    input_data : str or dict
        Path to a FASTA file or a dictionary of sequences.
    invalid_residues : str
        Str of invalid single letter residue codes. Sequences containing invalid residues will be filtered out.

    Returns
    -------
    Dict[str, str]
        Dictionary of filtered sequences without any invalid residues.
    """
    
    if invalid_residues is not None:
        invalid_residues = set(invalid_residues.upper())

    # Read input
    if isinstance(input_data, str):
        seq_dict = {
            record.id: str(record.seq)
            for record in SeqIO.parse(input_data, "fasta")
        }
    elif isinstance(input_data, dict):
        seq_dict = input_data
    else:
        raise TypeError("input_data must be a FASTA file path or a dictionary in the format id: sequence.")
    
    if invalid_residues is None:
        return seq_dict
    else:
        # Filter out sequences with invalid residues
        filtered_dict = {
            seq_id: seq for seq_id, seq in seq_dict.items()
            if not invalid_residues.intersection(seq.upper())
        }
        return filtered_dict
    
def main():
    parser = argparse.ArgumentParser(description="Filter fasta file by sequence length and invalid residues.")
    parser.add_argument("-i", "--input", required=True, help="Path to fasta file to be filtered.")
    parser.add_argument("-o", "--output", required=True, help="Path to output filtered fasta file.")
    parser.add_argument("-l", "--max_length", required=False, type=int, help="Maximum length of sequences to keep.")
    parser.add_argument("-r", "--invalid_residues", required=False, help="String of invalid single letter residue codes.")

    args = parser.parse_args()

    seq_dict = fasta_to_dict(fasta_file = args.input)
    # Filter sequences by length and invalid residues if specified
    if args.max_length is not None:
        seq_dict = filter_seq_by_len(input_data = seq_dict, max_length = args.max_length)
    if args.invalid_residues is not None:
        seq_dict = filter_seq_by_res_id(input_data = seq_dict, invalid_residues = args.invalid_residues)
    # Write filtered sequences to output file
    dict_to_fasta(seq_dict = seq_dict, out_file = args.output)

if __name__ == "__main__":
    main()