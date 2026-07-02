process MAP_IDS {
    label 'python'
    cpus 1

    input:
    path input_fasta

    output:
    path '*_newIDs.fasta', emit: mapped_fasta
    path '*_protein_ID_map.json', emit: id_map

    script:
    """
    map_protein_ids.py --input_fasta ${input_fasta}
    """
}

process FILTER_FASTA {
    label 'python'
    cpus 1

    input:
    tuple path(input_fasta), val(tool_name), val(max_length), val(invalid_res)

    output:
    tuple val(tool_name), path("${tool_name}_input.fasta")

    script:
    """
    max_opt=""
    inv_opt=""

    if [ -n "${max_length}" ]; then
      max_opt="--max_length ${max_length}"
    fi

    if [ -n "${invalid_res}" ]; then
      inv_opt="--invalid_residues '${invalid_res}'"
    fi

    filter_fasta.py \
      --input ${input_fasta} \
      --output ${tool_name}_input.fasta \
      \$max_opt \
      \$inv_opt
    """
}