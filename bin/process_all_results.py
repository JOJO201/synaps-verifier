#!/usr/bin/env python3
import argparse
import csv
import re
import os
import json
import pandas as pd
from pathlib import Path
from goatools.obo_parser import GODag
from goatools.gosubdag.gosubdag import GoSubDag
from typing import Dict, Optional, Set
import os

# Global variables
ec_dict = {}
go_dict = {}
obsolete_gos = {}
transferred_ecs = {}

def load_ref_dicts(ref_dir: Path):
    global ec_dict, go_dict, obsolete_gos, transferred_ecs, godag
    with open(ref_dir / "ec_dict.json", "r") as f:
        ec_dict = json.load(f)
    with open(ref_dir / "go_dict.json", "r") as f:
        go_dict = json.load(f)
    with open(ref_dir / "obsolete_gos.json", "r") as f:
        obsolete_gos = json.load(f)
    with open(ref_dir / "transferred_ecs.json", "r") as f:
        transferred_ecs = json.load(f)
    godag = GODag(f"{ref_dir}/go-basic.obo", optional_attrs={'relationship'}, load_obsolete=True)
    

#Function to append GO predictions
def append_go_prediction(tool, go_term, probability: Optional[float] = None, extra_fields: Optional[dict] = None):
    go_name, go_namespace, go_description, ec_id, ec_name, rhea_id, rhea_description, parent_ids = go_dict[go_term][:8]
    prediction = {
        "tool": tool,
        "GO_term": go_term,
        "GO_namespace": go_namespace,
        "GO_name": go_name,
        "GO_description": go_description
    }
    if probability is not None:
        prediction["probability"] = probability
    if extra_fields:
        prediction.update(extra_fields)
    # Add EC and Rhea details if available
    if ec_id:
        prediction["EC_ID"] = ec_id
        prediction["EC_name"] = ec_name
    if rhea_id:
        prediction["Rhea_ID"] = rhea_id
        prediction["Rhea_description"] = rhea_description
    return prediction
    
#Function to append EC predictions
def append_ec_prediction(tool, prediction_id, probability: Optional[float] = None, extra_fields: Optional[dict] = None):
    ec_info = ec_dict.get(prediction_id)
    ec_description = ec_info[0]
    rhea_ids = ec_info[1] if ec_info[1] else None
    go_ids = ec_info[2]  if len(ec_info) > 2 else None
    prediction = {
        "tool": tool,
        "EC_ID": prediction_id,
        "EC_description": ec_description
    }
    if probability is not None:
        prediction["probability"] = probability
    if extra_fields:
        prediction.update(extra_fields)
    if rhea_ids:
        prediction["Rhea_ID"] = rhea_ids
    if go_ids:
        prediction["GO_term"] = go_ids
    return prediction

# Function to replace obsolete go terms and transferred ec numbers where updated terms or numbers are available
def replace_obsolete_terms(tool, fasta_id, probability, go_terms, ec_numbers, GO_sets, tool_pred_dict, unfiltered_pred_dict, extra_fields: Optional[dict] = None):
    for go_term in go_terms:
        if fasta_id in unfiltered_pred_dict and go_term in go_dict:
            if go_term in obsolete_gos:
                for replacement_id in obsolete_gos[go_term]:
                    if replacement_id not in GO_sets[fasta_id]: # GO_sets prevent identical predictions occurring from obsolete IDs
                        GO_sets[fasta_id].add(replacement_id)
                        tool_pred_dict[fasta_id].append(append_go_prediction(tool, replacement_id, probability, extra_fields))
                        unfiltered_pred_dict[fasta_id]["predictions"].append(append_go_prediction(tool, replacement_id, probability, extra_fields))
            else:
                if go_term not in GO_sets[fasta_id]:
                    GO_sets[fasta_id].add(go_term)
                    tool_pred_dict[fasta_id].append(append_go_prediction(tool, go_term, probability, extra_fields))
                    unfiltered_pred_dict[fasta_id]["predictions"].append(append_go_prediction(tool, go_term, probability, extra_fields))
    for ec_number in ec_numbers:
        if ec_number in ec_dict: 
            if ec_number in transferred_ecs:
                for transferred_ec in transferred_ecs[ec_number]:
                    tool_pred_dict[fasta_id].append(append_ec_prediction(tool, transferred_ec, probability, extra_fields))
                    unfiltered_pred_dict[fasta_id]["predictions"].append(append_ec_prediction(tool, transferred_ec, probability, extra_fields))
            else:
                tool_pred_dict[fasta_id].append(append_ec_prediction(tool, ec_number, probability, extra_fields))
                unfiltered_pred_dict[fasta_id]["predictions"].append(append_ec_prediction(tool, ec_number, probability, extra_fields))
    return tool_pred_dict, unfiltered_pred_dict
    

def process_blast_matches(unfiltered_pred_dict, result_file):
    GO_sets = {protein_id: set() for protein_id in unfiltered_pred_dict}
    blast_matches = {protein_id: [] for protein_id in unfiltered_pred_dict}

    # Read in Blast results
    results_df = pd.read_csv(result_file, sep="\t", header = 0, skip_blank_lines = True)
    # Add each result to unfiltered_pred_dict
    for row in results_df.itertuples(index=False):
        fasta_id = row.qseqid
        blast_metrics = {
            "pident": row.pident,
            "qcovs": row.qcovs,
            "evalue": row.evalue,
            "bitscore": row.bitscore
        }
        if pd.notna(row.GO_terms) and row.GO_terms != "":
            go_terms = row.GO_terms.split(";")
        else:
            go_terms = []
        if pd.notna(row.EC_numbers) and row.EC_numbers != "":
            ec_numbers = row.EC_numbers.split(";")
        else:
            ec_numbers = []
        blast_matches, unfiltered_pred_dict = replace_obsolete_terms('blast', fasta_id, None, go_terms, ec_numbers, GO_sets, blast_matches, unfiltered_pred_dict, blast_metrics)

    return blast_matches, unfiltered_pred_dict

def process_foldseek_matches(unfiltered_pred_dict, result_file):
    GO_sets = {protein_id: set() for protein_id in unfiltered_pred_dict}
    foldseek_matches = {protein_id: [] for protein_id in unfiltered_pred_dict}

    # Read in results
    results_df = pd.read_csv(result_file, sep="\t", header = 0, skip_blank_lines = True)
    # Add each result to unfiltered_pred_dict
    for row in results_df.itertuples(index=False):
        fasta_id = row.query
        foldseek_metrics = {
            "qtmscore": row.qtmscore,
            "ttmscore": row.ttmscore,
            "bits": row.bits,
            "evalue": row.evalue
        }
        if pd.notna(row.GO_terms) and row.GO_terms != "":
            go_terms = row.GO_terms.split(";")
        else:
            go_terms = []
        if pd.notna(row.EC_numbers) and row.EC_numbers != "":
            ec_numbers = row.EC_numbers.split(";")
        else:
            ec_numbers = []
        foldseek_matches, unfiltered_pred_dict = replace_obsolete_terms('foldseek', fasta_id, None, go_terms, ec_numbers, GO_sets, foldseek_matches, unfiltered_pred_dict, foldseek_metrics)

    return foldseek_matches, unfiltered_pred_dict

def process_clean_preds(unfiltered_pred_dict, result_file, cutoff):
    GO_sets = {protein_id: set() for protein_id in unfiltered_pred_dict}
    clean_preds = {protein_id: [] for protein_id in unfiltered_pred_dict}

    with open(result_file, 'r') as file:
        reader = csv.reader(file)
        next(reader, None) # Skip header
        for row in reader:
            if not row or not any(cell.strip() for cell in row): # Skip completely empty lines
                continue
            fasta_id = row[0].split()[0]
            if fasta_id in unfiltered_pred_dict:
                for col in row[1:]: # loop through predictions for a single protein
                    if not col.strip():
                        continue
                    ec_prediction, probability_str = col.split('/')
                    probability = float(probability_str)
                    if probability >= cutoff:
                        ec_number = ec_prediction[3:]
                        clean_preds, unfiltered_pred_dict = replace_obsolete_terms('clean', fasta_id, probability, [], [ec_number], GO_sets, clean_preds, unfiltered_pred_dict)

    return clean_preds, unfiltered_pred_dict

def process_deepgose_preds(unfiltered_pred_dict, result_file, cutoff):
    GO_sets = {protein_id: set() for protein_id in unfiltered_pred_dict}
    deepgose_preds = {protein_id: [] for protein_id in unfiltered_pred_dict}

    # Read in results
    results_df = pd.read_csv(result_file, sep="\t", header = 0, skip_blank_lines = True)
    # Add each result to unfiltered_pred_dict
    for row in results_df.itertuples(index=False):
        fasta_id = row.fasta_id.split()[0]
        probability = row.confidence
        if probability >= cutoff:
            deepgose_preds, unfiltered_pred_dict = replace_obsolete_terms('deepgose', fasta_id, probability, [row.predicted_label], [], GO_sets, deepgose_preds, unfiltered_pred_dict)

    return deepgose_preds, unfiltered_pred_dict

def process_proteinfer_preds(unfiltered_pred_dict, result_file, cutoff):
    GO_sets = {protein_id: set() for protein_id in unfiltered_pred_dict}
    proteinfer_preds = {protein_id: [] for protein_id in unfiltered_pred_dict}

    # Read in results
    results_df = pd.read_csv(result_file, sep="\t", header = 0, skip_blank_lines = True)
    # Add each result to unfiltered_pred_dict
    for row in results_df.itertuples(index=False):
        fasta_id = row.sequence_name.split()[0]
        probability = row.confidence
        prediction_id = str(row.predicted_label)
        description = row.description
        if probability >= cutoff:
            if prediction_id.startswith("Pf"):
                prediction = {
                    "tool": "proteinfer",
                    "pfam_prediction": prediction_id,
                    "pfam_description": description,
                    "probability": probability
                }
                unfiltered_pred_dict[fasta_id]["predictions"].append(prediction)  
            elif prediction_id.startswith("GO:"):
                proteinfer_preds, unfiltered_pred_dict = replace_obsolete_terms('proteinfer', fasta_id, probability, [prediction_id], [], GO_sets, proteinfer_preds, unfiltered_pred_dict) 
            elif prediction_id.startswith("EC:"):  
                ec_number = prediction_id[3:]
                proteinfer_preds, unfiltered_pred_dict = replace_obsolete_terms('proteinfer', fasta_id, probability, [], [ec_number], GO_sets, proteinfer_preds, unfiltered_pred_dict) 

    return proteinfer_preds, unfiltered_pred_dict

def process_protrek_preds(unfiltered_pred_dict, result_file, cutoff):
    GO_sets = {protein_id: set() for protein_id in unfiltered_pred_dict}
    protrek_preds = {protein_id: [] for protein_id in unfiltered_pred_dict}

    # Read in results
    results_df = pd.read_csv(result_file, sep="\t", header = 0, skip_blank_lines = True)
    # Add each result to unfiltered_pred_dict
    for row in results_df.itertuples(index=False):
        fasta_id = row.query_id
        probability = row.similarity_score
        if pd.notna(row.GO_terms) and row.GO_terms != "":
            go_terms = row.GO_terms.split(";")
        else:
            go_terms = []
        if pd.notna(row.EC_numbers) and row.EC_numbers != "":
            ec_numbers = row.EC_numbers.split(";")
        else:
            ec_numbers = []
        if probability >= cutoff:
            protrek_preds, unfiltered_pred_dict = replace_obsolete_terms('protrek', fasta_id, probability, go_terms, ec_numbers, GO_sets, protrek_preds, unfiltered_pred_dict)

    return protrek_preds, unfiltered_pred_dict

# Functions to filter out parent terms per tool
def is_ec_ancestor(potential_ancestor: str, term: str) -> bool:
    """
    Check if one EC number is an ancestor of another.
    Example: '1.1.-.-' is an ancestor of '1.1.2.3'
    """
    if not (potential_ancestor and term):
        return False
        
    # Split the EC numbers into their components
    ancestor_parts = potential_ancestor.split('.')
    term_parts = term.split('.')
    
    # Check if lengths match basic format
    if len(ancestor_parts) != 4 or len(term_parts) != 4:
        return False
    
    # Compare each level
    for a, t in zip(ancestor_parts, term_parts):
        if a == '-':
            return True
        if a != t:
            return False
    return False
    
def build_ancestor_cache(go_terms: Set[str], godag: GODag) -> Dict[str, Set[str]]:
    """
    Build a cache of ancestors for all GO terms at once.
    
    Args:
        go_terms: Set of all GO terms to process
        godag: GO DAG object
    
    Returns:
        Dictionary mapping GO terms to their ancestor sets
    """
    # Create GoSubDag for all terms at once
    gosubdag = GoSubDag(go_terms, godag, relationships={'part_of', 'regulates', 'negatively_regulates', 'positively_regulates'}, prt=None)
    return gosubdag.rcntobj.go2ancestors
    
def filter_ancestor_terms(data: dict, godag: GODag) -> dict:
    """
    Filter out GO terms and EC numbers that are ancestors of other terms.
    
    Args:
        data: Dictionary with sequence IDs as keys and lists of annotation dicts as values
        godag: Loaded GO DAG object
    
    Returns:
        Filtered dictionary with ancestor terms removed
    """
    filtered_data = {}
    
    # First, collect all unique GO terms across all sequences
    all_go_terms = set()
    for annotations in data.values():
        for annot in annotations:
            if 'GO_term' in annot:
                go_term = annot['GO_term']
                if isinstance(go_term, list):
                    all_go_terms.update(go_term)
                else:
                    all_go_terms.add(go_term)
    
    # Build ancestor cache for all GO terms at once
    go_ancestor_cache = build_ancestor_cache(all_go_terms, godag)
    
    # Process each sequence
    for seq_id, annotations in data.items():
        if not annotations:
            filtered_data[seq_id] = []
            continue
        
        # Group annotations by type
        go_terms = []
        ec_terms = []
        other_terms = []
        
        for annot in annotations:
            if 'GO_term' in annot:
                go_terms.append(annot)
            elif 'EC_ID' in annot:
                ec_terms.append(annot)
            else:
                other_terms.append(annot)
        
        # Filter GO terms using cached ancestors
        filtered_go = []
        for term1 in go_terms:
            is_ancestor = False
            go_id1 = term1['GO_term']
            if isinstance(go_id1, list):
                go_id1 = go_id1[0]
            
            for term2 in go_terms:
                if term1 == term2:
                    continue
                
                go_id2 = term2['GO_term']
                if isinstance(go_id2, list):
                    go_id2 = go_id2[0]
                
                # Use cached ancestors
                if go_id2 in go_ancestor_cache and go_id1 in go_ancestor_cache[go_id2]:
                    is_ancestor = True
                    break
            
            if not is_ancestor:
                filtered_go.append(term1)
        
        # Filter EC terms efficiently
        filtered_ec = []
        ec_terms.sort(key=lambda x: x['EC_ID'])  # Sort to optimize comparisons
        for i, term1 in enumerate(ec_terms):
            is_ancestor = False
            for term2 in ec_terms[i+1:]:  # Only compare with terms after current
                if term1 == term2:
                    continue
                if is_ec_ancestor(term1['EC_ID'], term2['EC_ID']):
                    is_ancestor = True
                    break
            
            if not is_ancestor:
                filtered_ec.append(term1)
        
        # Combine filtered terms
        filtered_data[seq_id] = filtered_go + filtered_ec + other_terms
    
    return filtered_data

def main():
    parser = argparse.ArgumentParser(description='Compile annotations from each separate tool into single tsv file.')
    parser.add_argument("--mapping_file", type=str, required=True, help='File containing mappings of new protein ids to original ids, descriptions and sequences.')
    parser.add_argument("-o", "--out_dir", type=str, required=True, help='Directory where output will be written.')
    parser.add_argument("-r", "--ref_dir", type=str, required=True, help="Dir where json files mapping sprot IDs to GO, EC and Rhea numbers and go database files are located.")
    parser.add_argument("--blast_results", type=str, required=False)
    parser.add_argument("--foldseek_results", type=str, required=False)
    parser.add_argument("--clean_results", type=str, required=False)
    parser.add_argument("--clean_min_prob", type=float, required=False)
    parser.add_argument("--deepgose_results", type=str, required=False)
    parser.add_argument("--deepgose_min_prob", type=float, required=False)
    parser.add_argument("--proteinfer_results", type=str, required=False)
    parser.add_argument("--proteinfer_min_prob", type=float, required=False)
    parser.add_argument("--protrek_results", type=str, required=False)
    parser.add_argument("--protrek_min_prob", type=float, required=False)

    args = parser.parse_args()
    mapping_file = args.mapping_file
    ref_dir = Path(args.ref_dir)
    out_dir = Path(args.out_dir)

    # Read in GO and EC dictionaries
    load_ref_dicts(ref_dir)

    # Initialize empty dictionaries
    unfiltered_pred_dict = {}
    filtered_pred_dict = {}

    # Parse FASTA mapping file and create dictionary of protein names: {"description": "", "predictions": []}
    with open(mapping_file, 'r') as file:
        protein_mapping_dict = json.load(file)
    for protein, info in protein_mapping_dict.items():
        protein_length = len(info[2]) if len(info) > 2 and info[2] else 0
        unfiltered_pred_dict[protein] = {"description": info[1], "protein_length": protein_length, "predictions": []}
        filtered_pred_dict[protein] = {"description": info[1], "protein_length": protein_length, "predictions": []}
    
    # Append tool results to unfiltered_pred_dict
    unfiltered_dictionaries = []
    if args.blast_results is not None:
        blast_matches, unfiltered_pred_dict = process_blast_matches(unfiltered_pred_dict, args.blast_results)
        unfiltered_dictionaries.append(blast_matches)
    if args.foldseek_results is not None:
        foldseek_matches, unfiltered_pred_dict = process_foldseek_matches(unfiltered_pred_dict, args.foldseek_results)
        unfiltered_dictionaries.append(foldseek_matches)
    if args.clean_results is not None:
        clean_preds, unfiltered_pred_dict = process_clean_preds(unfiltered_pred_dict, args.clean_results, args.clean_min_prob)
        unfiltered_dictionaries.append(clean_preds)
    if args.deepgose_results is not None:
        deepgose_preds, unfiltered_pred_dict = process_deepgose_preds(unfiltered_pred_dict, args.deepgose_results, args.deepgose_min_prob)
        unfiltered_dictionaries.append(deepgose_preds)
    if args.proteinfer_results is not None:
        proteinfer_preds, unfiltered_pred_dict = process_proteinfer_preds(unfiltered_pred_dict, args.proteinfer_results, args.proteinfer_min_prob)
        unfiltered_dictionaries.append(proteinfer_preds)
    if args.protrek_results is not None:
        protrek_preds, unfiltered_pred_dict = process_protrek_preds(unfiltered_pred_dict, args.protrek_results, args.protrek_min_prob)
        unfiltered_dictionaries.append(protrek_preds)

    for dictionary in unfiltered_dictionaries:
        filtered_dictionary = filter_ancestor_terms(dictionary, godag)
        for fasta_id, prediction in filtered_dictionary.items():
            filtered_pred_dict[fasta_id]["predictions"].extend(prediction)

    # Map protein ids back to original ids
    for new_id in list(unfiltered_pred_dict.keys()):
        orig_id = protein_mapping_dict[new_id][0]
        unfiltered_pred_dict[orig_id] = unfiltered_pred_dict.pop(new_id)
        filtered_pred_dict[orig_id] = filtered_pred_dict.pop(new_id)

    # Write filtered predictions to json and tsv files
    output_name = os.path.join(out_dir, str(os.path.basename(mapping_file)).removesuffix("_protein_ID_map.json") + "_ALL_ANNOTATIONS")
    with open(output_name + '.json', 'w') as json_file:
        json.dump(filtered_pred_dict, json_file, indent=2)

    # Write predictions to tsv
    headers = ['Protein ID', 'Description', 'Protein length', 'Tool', 'Probability', 'E-value', 'BLAST pident', 'BLAST qcovs', 'BLAST bitscore', 'Foldseek bitscore', 'Foldseek qtmscore', 'Foldseek ttmscore', 'EC number', 'EC Name', 'GO number', 'GO category', 'GO name', 'GO Description', 'Rhea ID']
    data = []  # List to store row data

    for key, value in filtered_pred_dict.items():
        protein_id = key
        description = value['description']
        protein_length = value.get('protein_length', 'NA')
        for prediction in value['predictions']:
            # Use .get() with default 'NA' to handle missing keys efficiently
            row = {
                'Protein ID': protein_id,
                'Description': description,
                'Protein length': protein_length,
                'Tool': prediction.get('tool', 'NA'),
                'Probability': prediction.get('probability', 'NA'),
                'E-value': prediction.get('evalue', 'NA'),
                'BLAST pident': prediction.get('pident', 'NA'),
                'BLAST qcovs': prediction.get('qcovs', 'NA'),
                'BLAST bitscore': prediction.get('bitscore', 'NA'),
                'Foldseek bitscore': prediction.get('bits', 'NA'),
                'Foldseek qtmscore': prediction.get('qtmscore', 'NA'),
                'Foldseek ttmscore': prediction.get('ttmscore', 'NA'),
                'EC number': str(prediction.get('EC_ID', 'NA')).replace("[", "").replace("]", "").replace("'", ""),
                'EC Name': prediction.get('EC_description', 'NA'),
                'GO number': str(prediction.get('GO_term', 'NA')).replace("[", "").replace("]", "").replace("'", ""),
                'GO category': prediction.get('GO_namespace', 'NA'),
                'GO name': prediction.get('GO_name', 'NA'),
                'GO Description': prediction.get('GO_description', 'NA'),
                'Rhea ID': str(prediction.get('Rhea_ID', 'NA')).replace("[", "").replace("]", "").replace("'", "")
            }
            data.append(row)

    # Create DataFrame in one step
    pred_df = pd.DataFrame(data, columns=headers)

    sorted_pred_df = pred_df.sort_values(by='Protein ID', ascending=True)
    sorted_pred_df.to_csv(output_name + '.tsv', sep='\t', index=False)

if __name__ == "__main__":
    main()
