process RUN_FOLDSEEK {
    label 'gpu'
    
    input:
    path pdb_files

    output:
    path "foldseek_output_raw.tsv"

    script:
    """

    foldseek easy-search ./*.pdb \
        ${projectDir}/reference_files/foldseek_db/afdb_swissprot \
        foldseek_output_raw.tsv foldseek_tmp \
        --max-seqs $params.foldseek.max_target_seqs \
        --format-mode 4 \
        --format-output query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,rmsd,prob,qtmscore,ttmscore,qcov,tcov,qlen,tlen,theader,taxname

    """

}

process ANNOTATE_FOLDSEEK_HITS {
    label 'python'
    
    input:
    path foldseek_results

    output:
    path "foldseek_output_unfiltered.tsv", emit: foldseek_unfiltered
    path "foldseek_output_filtered.tsv", emit: foldseek_filtered

    script:
    """

    uniprot2function_foldseek.py \
    -i ${foldseek_results} \
    --ref_dir ${projectDir}/reference_files \
    --min_bit_score ${params.foldseek.min_bit_score} \
    --min_qtmscore ${params.foldseek.min_qtmscore} \
    --min_ttmscore ${params.foldseek.min_ttmscore} \
    -o foldseek_output

    """

}