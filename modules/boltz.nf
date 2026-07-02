process WRITE_BOLTZ_YAML {
    label 'python'
    
    input:
    tuple path(input_fasta), val(colabfold_msa_dir), val(msa_process_dummy_signal)

    output:
    path "boltz_yaml/"

    script:
    """

    write_boltz_yaml.py --fasta_file ${input_fasta} \
        --msa_dir ${colabfold_msa_dir} \
        --output_dir boltz_yaml

    """

}

process RUN_BOLTZ {
    label 'gpu'
    
    input:
    path yaml_dir

    output:
    path "boltz_results/predictions/*", emit: boltz_output
    path "foldseek_pdbs/*.pdb", emit: foldseek_input

    script:
    """
    export CUDA_LAUNCH_BLOCKING=1
    export TORCH_SHOW_CPP_STACKTRACES=1

    boltz predict ${yaml_dir} \
        --cache $params.cache_dir \
        --out_dir . \
        --diffusion_samples $params.boltz.diffusion_samples \
        --output_format pdb \
        --num_workers 4 \
        --preprocessing-threads 2 \
        --use_potentials

    mv boltz_results_boltz_yaml/ boltz_results/

    # Copy results above min confidence to separate directory for input to foldseek
    mkdir -p foldseek_pdbs
    for json in boltz_results/predictions/*/confidence_*_model_0.json; do
        basename=`basename \$json _model_0.json`
        protein_name="\${basename#confidence_}"
        ptm=\$(jq -r '.ptm' "\$json")
        if awk -v ptm="\$ptm" 'BEGIN {exit !(ptm > $params.foldseek.min_boltz_ptm)}'; then
            cp boltz_results/predictions/\${protein_name}/\${protein_name}_model_0.pdb foldseek_pdbs/\${protein_name}.pdb
        fi
    done

    """

}