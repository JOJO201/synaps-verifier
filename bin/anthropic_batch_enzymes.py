#!/usr/bin/env python3

import json
import glob
from pathlib import Path
import os
import pandas as pd
import argparse
import re
import time
import anthropic
from anthropic.types.message_create_params import MessageCreateParamsNonStreaming
from anthropic.types.messages.batch_create_params import Request

def generate_prompts(enzyme_id_file, function_predictions, species_name):
    queries = []
    #initialise dictionary with function predictions
    with open(function_predictions, 'r') as file:
        pred_dict = json.load(file)

    with open(enzyme_id_file, 'r') as file:
        for line in file:
            if line.strip():
                protein_id = line.replace("\n", "")
                ec_numbers = []
                # Appends full EC numbers only
                ec_numbers = [prediction["EC_ID"] for prediction in pred_dict[protein_id]['predictions'] if "EC_ID" in prediction and "-" not in prediction["EC_ID"]]
                flattened = [subitem for item in ec_numbers for subitem in (item if isinstance(item, list) else [item])] #convert inner lists to items in the outer list
                ec_numbers = list(set(flattened)) # Remove duplicates

                # Don't generate prompts for sequences with no predicted full EC numbers
                if not ec_numbers:
                    continue
                else:
                    ec_numbers.append('not an enzyme') # give option to choose not an enzyme
                    ec_numbers = [x for x in ec_numbers if x != "0.0.0.0"] # remove EC number 0.0.0.0
                        
                prompt = f""" The protein {protein_id} from {species_name} has been assigned the description:
                "{pred_dict[protein_id]['description']}" 
                and is {pred_dict[protein_id]['protein_length']} residues long. 
                
                Note that this description may be either computationally generated or based on experimental evidence.

                Here is a set of protein function predictions provided by BLAST sequence alignment, 
                Foldseek structure alignment and/or various deep-learning tools:
                {pred_dict[protein_id]['predictions']}

                Your task is to evaluate the evidence and infer the most likely enzymatic function of this protein.

                Your tasks are as follows:
                1. Assign the most likely EC number, or conclude "not an enzyme".
                2. Assign an alternative full 4-level EC number.
                - Only provide an alternative EC number if there is a credible alternative supported by strong evidence.
                - Otherwise indicate no second EC number.
                3. Determine the level of evidence supporting the most likely EC number.
                4. Predict the cellular compartment of the enzyme reaction substrates.
                5. Predict the cellular compartment of the enzyme reaction products.
                6. Determine whether the predicted enzymatic process depends on a nucleoside triphosphate.
                - Consider specifically ATP or GTP dependency.
                
                For every field, provide a brief justification grounded in the supplied evidence.
                Prioritize evidence over speculation.
                """

                queries.append({"protein_id": protein_id, "prompt": prompt, "ec_numbers": ec_numbers})

    return(queries)

def write_jsonl_from_list(input_list, output_file):
    with open(output_file, "w", encoding="utf-8") as f:
        for item in input_list:
            f.write(json.dumps(item, ensure_ascii=False) + "\n")

def get_claude_function_prediction(queries: list, my_api_key: str, model: str):
    client = anthropic.Anthropic(api_key=my_api_key)

    system_instruction = """You are an expert biochemist specialising in enzymes, metabolic pathways and function classification schemes such as enzyme commission numbers, Rhea numbers and Gene Ontology (GO). Your role is to evaluate heterogeneous function-prediction evidence for a single protein and infer the most likely enzymatic function, if any. You must prioritize evidence over speculation and avoid overcalling enzyme activity from generic or weak signals.
    You will be given:
    - a protein identifier
    - a species name
    - a free-text description
    - the protein length in residues
    - a list of predictions from one or more tools, including BLAST, Foldseek, CLEAN, DeepGO-SE, ProteInfer, and ProTrek

    Core decision rules:
    - Do not assume the supplied description is correct. Treat it as a weak prior unless strongly supported by the prediction evidence.
    - Do not assign an EC number unless there is evidence for catalysis, not merely binding, scaffolding, regulation or complex membership.
    - Consider the metabolism, physiology and known biochemical capabilities of the source species when judging plausibility. Prefer enzyme assignments that are biologically compatible with the organism’s likely metabolic network and downgrade functions that would be unexpected for the source species unless the evidence is exceptionally strong.
    - If species context meaningfully supports or contradicts a predicted enzyme function, mention this explicitly in the justification.
    -  Consider the length of the protein, noting that the smallest enzymes are around 100 residues long, but may be as small as 62 residues in very rare cases. 
    - Consider that more specific terms such as 4-level EC numbers and highly specific GO terms with few examples in SWISS-PROT and are harder to for machine learning models predict.

    How to interpret each tool:
    BLAST
    - BLAST provides sequence similarity and statistical significance of the query protein to manually curated proteins in the SWISS-PROT database.
    - Strong BLAST support requires a combination of: low E-value, high percent identity and high query coverage.
    - Give especially high weight to 100% BLAST matches when they also have essentially full-length coverage, negligible E-value, and a specific functional annotation. Exact or near-exact full-length matches should be prioritized over weaker indirect predictions from other tools unless there is strong contradictory evidence.
    - Interpret metrics in light of protein length. Longer proteins can yield significant matches from partial conserved regions, whereas shorter proteins can appear deceptively strong from short but perfect alignments.
    Foldseek
    - Foldseek provides structure-based similarity. 
    - Strong foldseek support requires a combination of: low E-value, high bitscore, high qtmscore and high ttmscore. 
    - Structure similarity supports shared fold, not necessarily shared chemistry.
    - When qtmscore is notably greater than ttmscore, treat structural hits as possible domain-level matches rather than automatic full-function matches.
    CLEAN
    - CLEAN is a deep-learning model for 4-level EC number prediction, trained with contrastive loss functions using the SWISS-PROT database. It should be weighted heavily for EC assignment.
    - CLEAN uses contrastive embedding distances to EC clusters and a max-separation procedure to choose plausible EC labels against a background-noise distance.
    - Its confidence is based on a Gaussian mixture model that asks whether the query-to-EC embedding distance looks more like a within-EC distribution than an across-EC distribution.
    - High-confidence full 4-level CLEAN predictions are especially important when they agree with catalytic GO terms, description, length, species context, and other tools.
    DeepGO-SE
    - DeepGO-SE is a deep-learning model trained using the SWISS-PROT database to project ESM2 protein embeddings into multiple geometric interpretations of the Gene Ontology that have been generated with ELEmbeddings. 
    - DeepGO-SE confidence scores are computed by projecting the protein's ESM2 sequence embedding into a geometric space where each GO term is represented as a sphere (n-ball). The score for a given GO term reflects how close the protein's position in this space is to the center of that term's sphere, adjusted by the sphere's radius. This value is passed through a sigmoid function to produce a score between 0 and 1.
    - Treat high confidence scores with caution.
    - DeepGO-SE is often more helpful for broad process, molecular-function category, or compartment hints than for exact EC assignment.
    ProteInfer
    - ProteInfer predicts GO and EC-related labels directly from sequence using convolutional neural networks trained using the SWISS-PROT database.
    - Treat its probabilities as model confidences suitable for ranking and thresholding, not as definitive mechanistic proof.
    - ProteInfer can be very useful when it predicts a specific full EC number or a specific catalytic GO term that is also supported by other evidence.
    - Treat high confidence scores with caution and do not overinterpret 1.0 scores as certainty.
    ProTrek
    - ProTrek is an embedding-retrieval method trained using a contrastive learning approach acrosee protein sequence, structure, and function text.
    - Treat ProTrek scores are based on the dot product between the query protein and target protein.
    - Use ProTrek as supportive evidence when it converges with BLAST, Foldseek, CLEAN, or ProteInfer.

    How to weigh evidence across tools:
    Highest confidence:
    - a 100 percent full-length or near-full-length BLAST match to a specific enzyme annotation, especially when compatible with protein length and species biology
    - same full 4-level EC supported by multiple independent tools, especially CLEAN plus at least one of ProteInfer, BLAST, Foldseek, or ProTrek
    - specific catalytic GO terms consistent with the EC
    - description, protein length, and species metabolism compatible with the predicted enzyme family
    Moderate confidence:
    - one strong direct EC signal plus indirect support from catalytic GO terms, structure, sequence similarity, or species plausibility
    - or several consistent but indirect catalytic signals without perfect EC agreement
    Low confidence:
    - limited annotations
    - conflicting EC predictions with low probabilities
    - strong possibility that the protein is non-catalytic
    - predicted function is poorly compatible with the metabolism or biology of the source species
    """

    requests = []
    protein_id_map = {} # to map protein ids formatted for anthropic api back to original protein ids
    for item in queries:
        protein_id = item["protein_id"]
        protein_id_clean = re.sub(r'[^a-zA-Z0-9_-]', '-', protein_id) # remove characters that are invalid for custom_id
        prompt = item["prompt"]
        ec_numbers = item["ec_numbers"]
        
        protein_id_map[protein_id_clean] = protein_id

        request_obj = {
                "custom_id": protein_id_clean,
                "params": {
                    "model": model,
                    "max_tokens": 2000,
                    "system": system_instruction,
                    "tools": [
                    {
                        "name": "get_protein_function_prediction",
                        "description": "Reason over the most likely function of a protein given a set of function predictions.",
                        "input_schema": {
                            "type": "object",
                            "properties": {
                                "most_likely_EC_number": {
                                    "type": "string",
                                    "enum": ec_numbers
                                },
                                "alternative_EC_number": {
                                    "type": "string"
                                },
                                "EC_number_confidence": {
                                    "type": "string",
                                    "enum": ['low', 'medium', 'high']
                                },
                                "cellular_compartment_of_substrates": {
                                    "type": "string",
                                    "enum": ['extracellular', 'periplasm', 'cytosol', 'unknown']
                                },
                                "cellular_compartment_of_products": {
                                    "type": "string",
                                    "enum": ['extracellular', 'periplasm', 'cytosol', 'unknown']
                                },
                                "nucleoside_triphosphate_requirement": {
                                    "type": "string",
                                    "enum": ['ATP', 'GTP', 'not required']
                                },
                                "EC_assignment_reasoning": {
                                    "type": "string"
                                },
                            },
                        "required": ["most_likely_EC_number", "alternative_EC_number", "EC_number_confidence", "cellular_compartment_of_substrates", "cellular_compartment_of_products", "nucleoside_triphosphate_requirement", "EC_assignment_reasoning"]
                        }
                    }        
                ],
                    "messages": [{"role": "user", "content": prompt}],
            },
        }
        requests.append(request_obj)

    batch = client.messages.batches.create(
        requests = requests
    )

    batch_id = batch.id
    print(f"Batch submited: {batch_id}")
    print(f"Current status: {batch.processing_status}")

    # Poll until done
    while True:
        batch_status = client.messages.batches.retrieve(batch_id)
        if batch_status.processing_status == "ended":
            with open('msgbatch_id.txt', 'w') as f:
                f.write(batch_id)
            print("Batch complete!")
            break
        time.sleep(120)
    
    return batch_id, protein_id_map

def main():
    parser = argparse.ArgumentParser(description='LLM reasoning over function predictions.')
    parser.add_argument('--func_pred_json', required=True, help='Path to json file containing function predictions.')
    parser.add_argument('--species_name', type=str, required=True, help='Name of species.')
    parser.add_argument('--enzyme_id_file', required=True, help='Txt file containing list of protein IDs (one ID per line).')
    parser.add_argument('--model', required=True, type=str, help='Anthropic model to be used. E.g. claude-sonnet-4-6, claude-haiku-4-5')
    parser.add_argument('--jobname', required=True, type=str, help='Anthropic model to be used. E.g. claude-sonnet-4-6, claude-haiku-4-5')
    parser.add_argument('--output_dir', default=Path('.'), type=Path, help='Dir where input prompts will be saved. Default is current working dir.')

    args = parser.parse_args()

    # Get api key
    my_api_key = os.environ.get('ANTHROPIC_API_KEY')

    # Make output directory if it doesn't exist
    output_dir = args.output_dir
    output_dir.mkdir(parents=False, exist_ok=True)

    # Generate prompts
    queries = generate_prompts(args.enzyme_id_file, args.func_pred_json, args.species_name)
    
    # Write prompts to a jsonl file 
    prompts_outfile = os.path.join(output_dir, args.jobname + "_claude_enzyme_prompts.jsonl")
    write_jsonl_from_list(queries, prompts_outfile)

    # Submit batch request
    batch_id, protein_id_map = get_claude_function_prediction(queries, my_api_key, args.model)
    # Output can be downloaded from https://platform.claude.com/ > analytics  > batches

    # Write json file mapping 'cleaned' protein ids back to original ids 
    protein_id_map_outfile = os.path.join(output_dir, 'anthropic_protein_ID_map.json')
    with open(protein_id_map_outfile, 'w') as json_file:
        json.dump(protein_id_map, json_file, indent=2)

if __name__ == "__main__":
    main()
