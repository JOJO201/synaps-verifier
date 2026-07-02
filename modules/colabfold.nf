process GENERATE_MSAS {
    label 'gpu'
    
    input:
    path fasta_file

    output:
    path "colabfold_msas/*.a3m"

    script:
    def mmseqsOpt = task.ext.mmseqs_path ? "--mmseqs ${task.ext.mmseqs_path}" : ""

    """

    colabfold_search ${mmseqsOpt} \
    ${fasta_file} ${projectDir}/reference_files/colabfold_db colabfold_msas \
    --threads ${task.cpus}

    """
}