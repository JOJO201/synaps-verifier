process RUN_PROTEINFER {
    label 'gpu'
    
    input:
    path fasta_file
    path proteinfer_dir

    output:
    path "proteinfer_output.tsv"

    script:
    """
    export OMP_NUM_THREADS=${task.cpus}

    export WORKING_DIR=`pwd`
    cd proteinfer/
    python proteinfer.py -i \${WORKING_DIR}/${fasta_file} -o \${WORKING_DIR}/proteinfer_output.tsv --reporting_threshold ${params.proteinfer.min_probability} --num_ensemble_elements 5

    """
}