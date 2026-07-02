process PROCESS_ALL_ANNOTATIONS {
    label 'python'

    input:
    path mapping_file
    val blast_results
    val foldseek_results
    val clean_results
    val deepgose_results
    val proteinfer_results
    val protrek_results

    output:
    path "*_ALL_ANNOTATIONS.tsv", emit: tsv
    path "*_ALL_ANNOTATIONS.json", emit: json

    script:
    def blast_opt      = blast_results != 'EMPTY' ? "--blast_results ${blast_results}" : ""
    def foldseek_opt   = foldseek_results != 'EMPTY' ? "--foldseek_results ${foldseek_results}" : ""
    def clean_opt      = clean_results != 'EMPTY' ? "--clean_results ${clean_results} --clean_min_prob ${params.clean.min_probability}" : ""
    def deepgose_opt   = deepgose_results != 'EMPTY' ? "--deepgose_results ${deepgose_results} --deepgose_min_prob ${params.deepgose.min_probability}" : ""
    def proteinfer_opt = proteinfer_results != 'EMPTY' ? "--proteinfer_results ${proteinfer_results} --proteinfer_min_prob ${params.proteinfer.min_probability}" : ""
    def protrek_opt    = protrek_results != 'EMPTY' ? "--protrek_results ${protrek_results} --protrek_min_prob ${params.protrek.min_probability}" : ""

    """

    process_all_results.py \
    --mapping_file ${mapping_file} \
    -o . \
    -r ${projectDir}/reference_files \
    ${blast_opt} \
    ${foldseek_opt} \
    ${clean_opt} \
    ${deepgose_opt} \
    ${proteinfer_opt} \
    ${protrek_opt}

    """
}

process EXTRACT_ENZYMES_TRANSPORTERS {
    label 'python'

    input:
    path annotations_json

    output:
    path "*_enzymes_proteinIDs.txt", emit: enzymes
    path "*_transporters_proteinIDs.txt", emit: transporters

    script:
    """

    extract_enzymes_transporters.py \
    --input_json ${annotations_json} \
    --output_dir . \
    --goslim_subset ${projectDir}/reference_files/goslim_${params.goslim_subset}.obo \
    --go_obo_path ${projectDir}/reference_files/go-basic.obo

    """
}