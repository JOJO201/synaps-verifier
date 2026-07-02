process RUN_ESMFOLD {
    label 'gpu'
    
    input:
    path input_fasta

    output:
    path "pdb/*.pdb", emit: esmfold_output
    path "foldseek_pdbs/*.pdb", emit: foldseek_input

    script:
    """

    run_esmfold.py --fasta_file ${input_fasta} --output_dir pdb

    """
}