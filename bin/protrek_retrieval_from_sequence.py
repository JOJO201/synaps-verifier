#!/usr/bin/env python3
import warnings

warnings.filterwarnings("ignore", category=UserWarning)

import torch
import argparse
from Bio import SeqIO
import faiss
import numpy as np
import pandas as pd

from model.ProTrek.protrek_trimodal_model import ProTrekTrimodalModel

def main():
    parser = argparse.ArgumentParser(description='Swissprot protein retrieval from sequence using the ProTrek model.')
    parser.add_argument('--fasta_file', type=str, required=True, help='Fasta file containing protein sequences.')
    parser.add_argument('--faiss_index', type=str, required=True, help='Path to pre-computed faiss index used for retrieval. See https://github.com/westlake-repl/ProTrek for more info.')
    parser.add_argument('--index_id_file', type=str, required=True, help='Path to protein IDs corresponding to the specified faiss index.')
    parser.add_argument('--output', type=str, required=True, help='File where results will be saved in tsv format.')
    parser.add_argument('--top_k', type=int, default=5, help='Number of sequences to retrieve. Default = 5.')

    args = parser.parse_args()
    fasta_file = args.fasta_file
    faiss_index = args.faiss_index
    index_id_file = args.index_id_file
    top_k = args.top_k
    output = args.output

    # Load model for sequence embedding
    config = {
        "protein_config": "weights/ProTrek_650M/esm2_t33_650M_UR50D",
        "text_config": "weights/ProTrek_650M/BiomedNLP-PubMedBERT-base-uncased-abstract-fulltext",
        "structure_config": "weights/ProTrek_650M/foldseek_t30_150M",
        "from_checkpoint": "weights/ProTrek_650M/ProTrek_650M.pt",
    }
    device = "cuda"
    model = ProTrekTrimodalModel(**config).eval().to(device)

    ## Load faiss index to GPU
    # Create a StandardGpuResources object to encapsulate a chunk of GPU memory
    res = faiss.StandardGpuResources()
    # Read faiss CPU index file
    cpu_index = faiss.read_index(faiss_index)
    gpu_index = faiss.index_cpu_to_gpu(res, 0, cpu_index)
    gpu_index.metric_type = faiss.METRIC_INNER_PRODUCT

    # Load FASTA sequences
    records = list(SeqIO.parse(fasta_file, 'fasta'))
    query_ids = [r.id for r in records]
    query_seqs = [str(r.seq) for r in records]

    # Read in protein ids corresponding to faiss index (row no. corresponds to rank)
    index_ids = pd.read_csv(index_id_file, sep='\t')

    chunk_size = 5000  # number of sequences per big chunk

    # Initialise list to store results
    all_results = []

    with torch.no_grad():
        # Batch embedding calculations to prevent OOM errors
        for start in range(0, len(query_seqs), chunk_size):
            end = start + chunk_size
            chunk_ids = query_ids[start:end]
            chunk_seqs = query_seqs[start:end]

            # Get embeddings from ProTrek sequence model
            emb_t = model.get_protein_repr(chunk_seqs, batch_size=64)
            emb_np = emb_t.detach().float().cpu().contiguous().numpy()

            # Search FAISS index for top k matches
            scores, ranks = gpu_index.search(emb_np, top_k)

            for i, qid in enumerate(chunk_ids):
                for j in range(top_k):
                    all_results.append({
                        "query_id": qid,
                        "rank": j,
                        "target_id": index_ids.iloc[int(ranks[i, j]) -1, 0], # corresponding protein in faiss index
                        "score": float(scores[i, j]),
                    })

    # Write results to .tsv file
    results_df = pd.DataFrame(all_results)
    results_df.columns = ['query_id', 'rank', 'target_id', 'similarity_score']
    results_df.to_csv(output, index=False, sep='\t')

if __name__ == "__main__":
    main()