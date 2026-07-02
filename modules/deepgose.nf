process RUN_DEEPGOSE {
    label 'gpu'
    
    input:
    path fasta_file

    output:
    path "deepgose_predictions.tsv"

    script:
    """

    export HOME=$params.cache_dir
    export DGLBACKEND=pytorch 

    mkdir data
    cp -r ${projectDir}/tools/deepgose/data/* data/
    
    python ${params.tools_dir}/deepgo2/predict.py -if ${fasta_file} --threshold $params.deepgose.min_probability --device cuda

    gzip -d *_preds_*.tsv.gz # decompress output files
    cat *_preds_*.tsv >> deepgose_predictions.tsv
    sed -i '1s/^/fasta_id\\tpredicted_label\\tconfidence\\n/' deepgose_predictions.tsv # add a header line for downstream processing
    
    """
}