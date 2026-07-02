#!/usr/bin/env python3

from transformers import AutoTokenizer, EsmForProteinFolding
from transformers.models.esm.openfold_utils.protein import to_pdb, Protein as OFProtein
from transformers.models.esm.openfold_utils.feats import atom14_to_atom37
import torch
import os
import sys
import argparse
from Bio import SeqIO

def main():
    parser = argparse.ArgumentParser(description='Predict structure from protein sequence using ESMfold.')
    parser.add_argument('--fasta_file', type=str, required=True, help='Fasta file containing protein sequences.')
    parser.add_argument('--output_dir', type=str, required=True, help='Directory where output will be written.')

    args = parser.parse_args()
    fasta_file = args.fasta_file
    output_dir = args.output_dir

    results_dir = os.path.join(output_dir, 'esmfold_output')
    if not os.path.exists(results_dir):
        os.makedirs(results_dir)

    tokenizer = AutoTokenizer.from_pretrained("facebook/esmfold_v1")
    model = EsmForProteinFolding.from_pretrained("facebook/esmfold_v1", low_cpu_mem_usage=True)

    model = model.cuda()

    #Mem / speed optimisation
    model.esm = model.esm.half()
    torch.backends.cuda.matmul.allow_tf32 = True

    #Function to convert output to pdb
    def convert_outputs_to_pdb(outputs):
        final_atom_positions = atom14_to_atom37(outputs["positions"][-1], outputs)
        outputs = {k: v.to("cpu").numpy() for k, v in outputs.items()}
        final_atom_positions = final_atom_positions.cpu().numpy()
        final_atom_mask = outputs["atom37_atom_exists"]
        pdbs = []
        for i in range(outputs["aatype"].shape[0]):
            aa = outputs["aatype"][i]
            pred_pos = final_atom_positions[i]
            mask = final_atom_mask[i]
            resid = outputs["residue_index"][i] + 1
            pred = OFProtein(
                aatype=aa,
                atom_positions=pred_pos,
                atom_mask=mask,
                residue_index=resid,
                b_factors=outputs["plddt"][i],
                chain_index=outputs["chain_index"][i] if "chain_index" in outputs else None,
            )
            pdbs.append(to_pdb(pred))
        return pdbs

    #Reduce chunk size (e.g. from 128 to 64) if getting out of mem errors, will cause slightly worse performance
    model.trunk.set_chunk_size(64)

    #Test sequence
    # test_protein = "MGAGASAEEKHSRELEKKLKEDAEKDARTVKLLLLGAGESGKSTIVKQMKIIHQDGYSLEECLEFIAIIYGNTLQSILAIVRAMTTLNIQYGDSARQDDARKLMHMADTIEEGTMPKEMSDIIQRLWKDSGIQACFERASEYQLNDSAGYYLSDLERLVTPGYVPTEQDVLRSRVKTTGIIETQFSFKDLNFRMFDVGGQRSERKKWIHCFEGVTCIIFIAALSAYDMVLVEDDEVNRMHESLHLFNSICNHRYFATTSIVLFLNKKDVFFEKIKKAHLSICFPDYDGPNTYEDAGNYIKVQFLELNMRRDVKEIYSHMTCATDTQNVKFVFDAVTDIIIKENLKDCGLF"
    # tokenized_input = tokenizer([test_protein], return_tensors="pt", add_special_tokens=False)['input_ids']

    for record in SeqIO.parse(fasta_file, "fasta"):
        print(f"Processing protein: {record.id}")
        protein_seq = str(record.seq)
        tokenized_input = tokenizer([protein_seq], return_tensors="pt", add_special_tokens=False)['input_ids']

        #Move tokenised data to GPU
        tokenized_input = tokenized_input.cuda()

        #Get the model output
        with torch.no_grad():
            output = model(tokenized_input)

        pdb = convert_outputs_to_pdb(output)

        pdb_filename = os.path.join(results_dir, record.id + ".pdb")
        with open(pdb_filename, "w") as f:
            f.write("".join(pdb))

if __name__ == "__main__":
    main()