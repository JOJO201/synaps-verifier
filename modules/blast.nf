process RUN_BLAST {
    label 'gpu'
    
    input:
    path fasta_file

    output:
    path "blast_output_raw.tsv"

    script:
    """

    blastp -query ${fasta_file} -out blast_output_raw.tsv \
        -db ${projectDir}/reference_files/blast_db/uniprot_sprot \
        -evalue ${params.blast.max_evalue} \
        -word_size 3 \
        -matrix BLOSUM62 \
        -max_target_seqs ${params.blast.max_target_seqs} \
        -qcov_hsp_perc ${params.blast.min_qcov} \
        -outfmt "6 qseqid sseqid pident length qstart qend sstart send qcovs qcovhsp evalue bitscore" \
        -num_threads ${task.cpus}

    """
}

process ANNOTATE_BLAST_HITS {
    label 'python'
    cpus 1

    input:
    path blast_results

    output:
    path "blast_output_annotated_unfiltered.tsv", emit: blast_unfiltered
    path "blast_output_annotated_filtered.tsv", emit: blast_filtered

    script:
    """
    uniprot2function_blast.py \
        -b ${blast_results} \
        -o blast_output_annotated_unfiltered.tsv \
        --ref_dir ${projectDir}/reference_files

    # Filter by min_pident_perc
    awk -F'\\t' 'NR==1 || \$3 > ${params.blast.min_pident}' blast_output_annotated_unfiltered.tsv > blast_output_annotated_filtered.tsv

    """

}