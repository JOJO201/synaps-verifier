#!/usr/bin/env python3

import os, json, argparse
from pathlib import Path
from typing import Dict, Set
from goatools.obo_parser import GODag
from goatools.mapslim import mapslim
import statistics

def categorise_GO_predictions(prediction_dict: dict, go_obo: str, goslim_obo: str) -> Dict:
    go_dag = GODag(go_obo, load_obsolete=True)
    goslim_dag = GODag(goslim_obo, load_obsolete=True)
    
    grouped_predictions_all = {}

    for sequence_id in prediction_dict:
        grouped_predictions = {}
        for prediction in prediction_dict[sequence_id]['predictions']:
            #if prediction has a list of GO terms, use the least specific term for grouping into subsets
            if 'GO_term' in prediction and type(prediction['GO_term']) == list:
                min_depth = 999
                for go_term in prediction['GO_term']:
                    if go_dag[go_term].depth < min_depth:
                        min_depth = go_dag[go_term].depth
                        broadest_term = go_term
                group_id = str(mapslim(broadest_term, go_dag, goslim_dag)[0]).strip("{}'")
                # #replace list of GO_terms with broadest GO term for max_depth calculation below
                # prediction['GO_term'] = broadest_term
                if group_id in go_dag: #filters out predictions that weren't mapped
                    group_name = go_dag[group_id].name
                    if group_name in grouped_predictions:
                        grouped_predictions[group_name]['predictions'].append(prediction)
                    else:
                        grouped_predictions[group_name] = {}
                        grouped_predictions[group_name]['predictions'] = [prediction]
            #if prediction has a single GO term, group
            elif 'GO_term' in prediction and type(prediction['GO_term']) == str:
                group_id = str(mapslim(prediction['GO_term'], go_dag, goslim_dag)[0]).strip("{}'")
                if group_id in go_dag: #filters out predictions that weren't mapped
                    group_name = go_dag[group_id].name
                    if group_name in grouped_predictions:
                        grouped_predictions[group_name]['predictions'].append(prediction)
                    else:
                        grouped_predictions[group_name] = {}
                        grouped_predictions[group_name]['predictions'] = [prediction]
        grouped_predictions_all[sequence_id] = {'description': prediction_dict[sequence_id]['description'], 'groups': grouped_predictions}

    return grouped_predictions_all

def extract_transporters(prediction_dict: dict, grouped_predictions: dict) -> Set:
    GO_transporter_MF_categories = ['transport', 'transporter activity']
    GO_transporter_CC_categories = ['plasma membrane', 'cell outer membrane', 'cell wall']
    transport_proteins = set()

    # Extract protein IDs with EC class 7
    for sequence, info in prediction_dict.items(): 
        for prediction in info['predictions']:
            if 'EC_ID' in prediction:
                if type(prediction['EC_ID']) == str:
                    ec_class = prediction['EC_ID'].split('.')[0]
                    if ec_class == '7':
                        transport_proteins.add(sequence)
                        
    # Extract protein IDs with GO predictions that map to 'transport' or 'transporter activity' and relevant CC categories
    for sequence in grouped_predictions:
        if any(item in grouped_predictions[sequence]['groups'] for item in GO_transporter_MF_categories) and \
        any(item in grouped_predictions[sequence]['groups'] for item in GO_transporter_CC_categories):
            transport_proteins.add(sequence)
    print(f"Number of transporter proteins using GO / EC predictions: {len(transport_proteins)}")

    # Extract proteins with 'transport' or 'permease' in description which also have relevant CC predicitons
    transport_in_desc_count = 0
    for sequence, info in grouped_predictions.items():
        if "transport" in info['description'].lower() or "permease" in info['description'].lower():
            if any(item in info['groups'] for item in GO_transporter_CC_categories):
                transport_in_desc_count += 1
                if sequence not in transport_proteins:
                    transport_proteins.add(sequence)
    print(f"Number of proteins with 'transport' or 'permease' in description: {transport_in_desc_count}")

    print(f"Total number of predicted transport proteins: {len(transport_proteins)}.") 

    return transport_proteins

def extract_enzymes(prediction_dict: dict, grouped_predictions: dict) -> Set:
    enzymes = set()
    not_enzymes = set()
    enzymes_high_prob = set()

    EC_enzyme_classes = ['1', '2', '3', '4', '5', '6', '7']
    GO_enzyme_categories = ['catalytic activity'] # Other potential GO categories to consider: 'metabolic process', 'primary metabolic process', 'amino acid metabolic process', 'small molecule biosynthetic process'
    GO_non_metabolic_enzyme_categories = [
        'DNA replication', 'DNA repair', 'DNA recombination', 'DNA-templated transcription', 'translation'
    ] # Currently not in use

    #Extract protein IDs with EC class 1-7
    for sequence, info in prediction_dict.items(): 
        for prediction in info['predictions']:
            if 'EC_ID' in prediction:
                if type(prediction['EC_ID']) == str:
                    ec_class = prediction['EC_ID'].split('.')[0]
                    if ec_class in EC_enzyme_classes:
                        enzymes.add(sequence)

    # Extract protein IDs with GO predictions that map to 'catalytic activity'
    for sequence in grouped_predictions:
        if any(item in grouped_predictions[sequence]['groups'] for item in GO_enzyme_categories):
            enzymes.add(sequence)

    print(f"Number of predicted enzymes: {len(enzymes)}")

    enzyme_ase_in_desc_count = 0
    enzyme_ase_in_desc_new_count = 0

    for sequence, info in prediction_dict.items():
        if "enzyme" in info['description'].lower() or "ase" in info['description'].lower() :
            enzyme_ase_in_desc_count += 1
            if sequence not in enzymes:
                enzyme_ase_in_desc_new_count += 1
                enzymes.add(sequence)

    print(f"Number of proteins with 'enzyme' or 'ase' in description: {enzyme_ase_in_desc_count}.")
    print(f"Number of proteins with 'enzyme' or 'ase' in description not identified by other tools: {enzyme_ase_in_desc_new_count}.")
    print(f"Total number of enzymes: {len(enzymes)}.") 

    return enzymes

def main():
    parser = argparse.ArgumentParser(description='Categorise function predictions based on GO slim subsets and EC numbers and extract predicted enzymes and transport proteins.')
    parser.add_argument('--input_json', type=str, required=True, help='Json file containing processed function predictions.')
    parser.add_argument('--output_dir', type=str, required=True, help='Directory where output will be written.')
    parser.add_argument('--goslim_subset', type=str, help='GO slim subset used to categorise GO predictions.')
    parser.add_argument('--go_obo_path', type=str, required=True, help='Path to go-basic.obo file.')

    args = parser.parse_args()
    output_dir = args.output_dir
    input_json = args.input_json

    with open(input_json, 'r') as file:
        prediction_dict = json.load(file)
    print(f"Total number of sequences: {len(prediction_dict)}")

    go_obo = args.go_obo_path
    goslim_obo = args.goslim_subset
    
    grouped_predictions = categorise_GO_predictions(prediction_dict, go_obo, goslim_obo)
    transporters_set = extract_transporters(prediction_dict, grouped_predictions)
    enzymes_set = extract_enzymes(prediction_dict, grouped_predictions)

    basename = str(os.path.basename(input_json)).removesuffix("_ALL_ANNOTATIONS.json")
    transporters_filename = os.path.join(output_dir, basename + "_transporters_proteinIDs.txt")
    enzymes_filename = os.path.join(output_dir, basename + "_enzymes_proteinIDs.txt")

    with open(transporters_filename, 'w') as file:
        for protein in transporters_set:
            file.write(protein + '\n')

    with open(enzymes_filename, 'w') as file:
        for protein in enzymes_set:
            file.write(protein + '\n')

    # Check descriptions of proteins that are not in the enzymes category
    # print("List of non-enzyme proteins:")
    # for key, value in prediction_dict.items():
    #     if key in enzymes_set:
    #         print(prediction_dict[key]['description'])

if __name__ == "__main__":
    main()
