process RUN_PROTREK {
    label 'gpu'
    shell '/bin/bash', '-u'
    
    input:
    path fasta_file
    path protrek_dir

    output:
    path "protrek_output_raw.tsv"

    script:
    """
    export CUDA_VISIBLE_DEVICES=0

    export WORKING_DIR=`pwd`
    cd ProTrek
    cp ${projectDir}/bin/protrek_retrieval_from_sequence.py .

    protrek protrek_retrieval_from_sequence.py --fasta_file \${WORKING_DIR}/${fasta_file} --top_k 5 \
    --faiss_index "faiss_index/SwissProt/ProTrek_650M_UniRef50/sequence/sequence.index" \
    --index_id_file "faiss_index/SwissProt/ProTrek_650M_UniRef50/sequence/ids.tsv" \
    --output "\${WORKING_DIR}/protrek_output_raw.tsv"


    """
}

process ANNOTATE_PROTREK_HITS {
    label 'python'
    cpus 1

    input:
    path protrek_results

    output:
    path "protrek_output_annotated.tsv"

    script:
    """

    uniprot2function_protrek.py \
    -p ${protrek_results} \
    -o protrek_output_annotated.tsv \
    --ref_dir ${projectDir}/reference_files

    """

}