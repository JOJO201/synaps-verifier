process RUN_CLEAN {
    label 'gpu'
    container "${params.container_dir}/clean.sif"
    
    input:
    path fasta_file

    output:
    path "results/*_maxsep.csv"

    script:
    """
    # Set-up cache dirs
    export HOME=$params.cache_dir
    export XDG_CACHE_HOME="\${HOME}/.cache"
    export TORCH_HOME="\${HOME}/.cache/torch"
    mkdir -p "\${TORCH_HOME}"

    export WORKING_DIR=`pwd`
    mkdir -p \${WORKING_DIR}/data
    cp ${fasta_file} \${WORKING_DIR}/data
    cd /CLEAN/app/
    fasta_basename=`basename ${fasta_file} .fasta`
    python CLEAN_infer_fasta.py -d \${fasta_basename}
    sed -i '1i sequence_name,prediction' \${WORKING_DIR}/results/*_maxsep.csv # add a header line for downstream processing
    """
}