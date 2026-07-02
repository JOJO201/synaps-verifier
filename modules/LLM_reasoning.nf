process LLM_REASONING_ENZYMES {
    label 'external'
    secret 'ANTHROPIC_API_KEY'

    input:
    val jobname
    path annotations_json
    path enzyme_ids

    output:
    path "*_claude_enzyme_prompts.jsonl", emit: prompts
    path "msgbatch_id.txt", emit: batch_id
    path "*_claude_output_enzymes.jsonl", emit: claude_output_raw
    path "anthropic_protein_ID_map.json", emit: claude_protein_id_map

    script:
    """

    anthropic_batch_enzymes.py \
        --func_pred_json ${annotations_json} \
        --species_name '$params.species' \
        --enzyme_id_file ${enzyme_ids} \
        --model $params.LLM.model \
        --jobname ${jobname}

    msg_id=\$(<msgbatch_id.txt)

    curl "https://api.anthropic.com/v1/messages/batches/\${msg_id}/results" \
        --header "x-api-key: \$ANTHROPIC_API_KEY" \
        --header "anthropic-version: 2023-06-01" \
        >> ${jobname}_claude_output_enzymes.jsonl

    """
}

process PROCESS_CLAUDE {
    label 'python'

    input:
    val jobname
    path claude_out_jsonl
    path claude_protein_map

    output:
    path "*_claude_out_extended.tsv", emit: claude_out_extended_tsv
    path "*_claude_out_no_reasoning.tsv", emit: claude_out_tsv

    script:
    """

    claude_jsonl_to_tsv.py \
        --claude_jsonl_file ${claude_out_jsonl} \
        --protein_id_map ${claude_protein_map} \
        --jobname ${jobname}

    """
}