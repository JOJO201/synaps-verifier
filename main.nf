#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { MAP_IDS; FILTER_FASTA } from './modules/input_processing.nf'
include { GENERATE_MSAS } from './modules/colabfold.nf'
include { WRITE_BOLTZ_YAML; RUN_BOLTZ } from './modules/boltz.nf'
include { RUN_ESMFOLD } from './modules/esmfold.nf'
include { RUN_BLAST; ANNOTATE_BLAST_HITS } from './modules/blast.nf'
include { RUN_FOLDSEEK; ANNOTATE_FOLDSEEK_HITS } from './modules/foldseek.nf'
include { RUN_CLEAN } from './modules/clean.nf'
include { RUN_DEEPGOSE } from './modules/deepgose.nf'
include { RUN_PROTEINFER } from './modules/proteinfer.nf'
include { RUN_PROTREK; ANNOTATE_PROTREK_HITS } from './modules/protrek.nf'
include { PROCESS_ALL_ANNOTATIONS; EXTRACT_ENZYMES_TRANSPORTERS } from './modules/results_processing.nf'
include { LLM_REASONING_ENZYMES; PROCESS_CLAUDE } from './modules/LLM_reasoning.nf'

// Extract input fasta basename for naming output dir
fastaBasename = new File(params.input_fasta).name.replaceFirst(/\.[^.]+$/, '')

workflow {
    // Check that input fasta file is specified
    if( !params.input_fasta )
        error "Missing required parameter: --input_fasta"

    //  If running foldseek, check that structure prediction is enabled or pdb_dir is specified.
    if( params.tools.foldseek == true && !params.tools.structure_prediction ) {
        if ( !params.pdb_dir )
            error "Foldseek is set to true, but structure prediction is set to false and no pdb dir is specified."
    }

    // Check that OD number is specified if running with Virga profile
    if( workflow.profile == 'virga' && params.od_number != null ) {
        if( !(params.od_number ==~ /^OD-\d{6}$/) ) {
            error "Invalid od_number '${params.od_number}'. Expected format: OD-XXXXXX"
        }
    }

    println("**************************************************")
    println("             ░█▀▀░█░█░█▀█░█▀█░█▀█░█▀▀             ")
    println("             ░▀▀█░░█░░█░█░█▀█░█▀▀░▀▀█             ")
    println("             ░▀▀▀░░▀░░▀░▀░▀░▀░▀░░░▀▀▀             ")
    println("                                                  ")
    println("   SYNAPS Protein Function Prediction Pipeline.   ")
    println("**************************************************")
    println("* Processing input file: ${params.input_fasta} *")

    // If LLM is enabled check for valid parameters and api key.
    if( params.tools.LLM == true ) {
        if( params.LLM.llm_provider == 'anthropic' ) {
            if (!secrets.ANTHROPIC_API_KEY) {
                error "LLM reasoning with Claude is enabled, but the required secret is missing: ANTHROPIC_API_KEY. Add it with: nextflow secrets set ANTHROPIC_API_KEY <your-key>"
            }
        }
        else {
            error "Invalid llm_provider parameter specified. Available options: 'anthropic'"
        }
        println("Running with ${params.LLM.llm_provider} ${params.LLM.model} LLM enabled. NOTE: this step will incur usage costs.")
    }

    // set jobname based on input fasta for output file naming
    def jobname = fastaBasename

    // Generate list of enabled tools set in nextflow.config file
    def enabledTools = [] as List<String>
    params.tools.each { k, v ->
        if( k == 'LLM' ) return // skip LLM param
        if( k == 'structure_prediction' ) { 
            if( v && v.toString() != 'false' && !params.pdb_dir )
                enabledTools << v.toString()
        }
        else {
            if( v == true )
                enabledTools << k.toString()
        }
    }
    println("The following tools are enabled: ${enabledTools}")
    if( enabledTools.contains('boltz') )
        enabledTools << 'mmseqs2'

    // Begin workflow by creating input fasta channel
    input_fasta_ch = channel.fromPath(params.input_fasta, checkIfExists: true)

    // Map input IDs to new IDs for internal use, and create a reference mapping file
    map_ids_out = MAP_IDS(input_fasta_ch)
    newids_fasta_ch = map_ids_out.mapped_fasta.first() // value channel can be consumed multiple times
    id_map_ch = map_ids_out.id_map

    // Generate input for each enabled tool
    // Build tool-specific filter configs and store tool input channels
    def tool_config = [:] as Map<String, Map>
    def tool_input_fasta = [:] as Map<String, Channel>
    def tool_publish_input_fasta = [:] as Map<String, Channel>

    def toolFilterArgs = enabledTools.collect { String toolName ->
        def toolParams = (params[toolName] instanceof Map) ? (Map)params[toolName] : [:]
        def maxLen = toolParams.containsKey('max_seq_length') ? toolParams.max_seq_length : null
        def invRes = toolParams.containsKey('invalid_residues') ? toolParams.invalid_residues : null
        def maxBatch = toolParams.containsKey('max_seqs_per_batch') ? toolParams.max_seqs_per_batch : null

        // FILTER_FASTA expects val inputs, pass empty strings to skip each optional filter.
        def maxLenVal = (maxLen == null) ? '' : maxLen
        def invResVal = (invRes == null) ? '' : invRes

        tool_config[toolName] = [ maxBatch: maxBatch ]
        return tuple(toolName, maxLenVal, invResVal)
    }

    // Combine args for all tools into single channel to be passed to FILTER_FASTA process
    def toolFilterArgs_ch = Channel.from(toolFilterArgs)
    def filter_input_ch = newids_fasta_ch
        .combine(toolFilterArgs_ch)
        .map { row ->
            def (fasta, toolName, maxLenVal, invResVal) = row
            tuple(fasta, toolName, maxLenVal, invResVal)
        }

    // Filter fasta input per tool according to residue and length requirements
    def filtered_by_tool_ch = FILTER_FASTA(filter_input_ch)
    enabledTools.each { String toolName ->
        def maxBatch = tool_config[toolName].maxBatch
        def filtered_ch = filtered_by_tool_ch
            .filter { t, f -> t == toolName }
            .map { t, f -> f }

        tool_publish_input_fasta[toolName] = filtered_ch

        if( maxBatch != null ) {
            // Count FASTA entries and split only if above max_seqs_per_batch.
            def count_ch = filtered_ch.countFasta()
            def paired_ch = filtered_ch.combine(count_ch)

            def branched = paired_ch.branch {
                toSplit: { f, c -> (c as long) > (maxBatch as long) }
                pass: { f, c -> (c as long) <= (maxBatch as long) }
            }

            def pass_fasta_ch = branched.pass.map { f, c -> f }
            def split_fasta_ch = branched.toSplit
                .map { f, c -> f }
                .splitFasta(by: maxBatch as int, file: true)

            tool_input_fasta[toolName] = pass_fasta_ch.mix(split_fasta_ch)
        }
        else {
            tool_input_fasta[toolName] = filtered_ch
        }
    }

    // Create empty / null channels for optional outputs
    def blast_hits_unfiltered_ch = Channel.empty()
    def blast_hits_filtered_ch = Channel.empty()
    def clean_out_ch = Channel.empty()
    def deepgose_out_ch = Channel.empty()
    def proteinfer_out_ch = Channel.empty()
    def protrek_annotated_ch = Channel.empty()
    def msa_ch = Channel.empty()
    def boltz_out_pub = Channel.empty()
    def foldseek_in_ch = Channel.empty()
    def foldseek_hits_unfiltered_ch = Channel.empty()
    def foldseek_hits_filtered_ch = Channel.empty()
    def claude_prompts_ch = Channel.empty()
    def claude_batch_id_ch = Channel.empty()
    def claude_output_raw_ch = Channel.empty()
    def claude_output_short_tsv_ch = Channel.empty()
    def claude_output_extended_tsv_ch = Channel.empty()

    //// Run function prediction tools ////
    // Sequence only input //
    if( tool_input_fasta.containsKey('blast') ) {
        blast_out_ch = RUN_BLAST(tool_input_fasta['blast'])
        blast_annotated_ch = ANNOTATE_BLAST_HITS(blast_out_ch)
        // Merge unfiltered and filtered blast results into one file each
        blast_hits_unfiltered_ch = blast_annotated_ch.blast_unfiltered
            .collectFile(name: 'blast_hits_unfiltered.tsv',
                newLine: true,
                keepHeader: true,
                skip: 1
            )
        blast_hits_filtered_ch = blast_annotated_ch.blast_filtered
            .collectFile(name: 'blast_hits_filtered.tsv',
                newLine: true,
                keepHeader: true,
                skip: 1
            )
    }

    if( tool_input_fasta.containsKey('clean') ) {
        clean_out_ch = RUN_CLEAN(tool_input_fasta['clean'])
            .collectFile(name: 'clean_predictions.csv',
                newLine: true,
                keepHeader: true,
                skip: 1
            )
    }

    if( tool_input_fasta.containsKey('deepgose') ) {
        deepgose_out_ch = RUN_DEEPGOSE(tool_input_fasta['deepgose'])
            .collectFile(name: 'deepgose_predictions.tsv',
                newLine: true,
                keepHeader: true,
                skip: 1
            )
    }
    
    if( tool_input_fasta.containsKey('proteinfer') ) {
        proteinfer_dir = channel.fromPath("${projectDir}/tools/proteinfer")
        proteinfer_out_ch = RUN_PROTEINFER(tool_input_fasta['proteinfer'], proteinfer_dir)
            .collectFile(name: 'proteinfer_predictions.tsv',
                newLine: true,
                keepHeader: true,
                skip: 1
            )
    }

    if( tool_input_fasta.containsKey('protrek') ) {
        protrek_dir = channel.fromPath("${projectDir}/tools/ProTrek")
        protrek_out_ch = RUN_PROTREK(tool_input_fasta['protrek'], protrek_dir)
        protrek_annotated_ch = ANNOTATE_PROTREK_HITS(protrek_out_ch)
            .collectFile(name: 'protrek_output_annotated.tsv',
                newLine: true,
                keepHeader: true,
                skip: 1
            )
    }

    // Structure Prediction //
    if( tool_input_fasta.containsKey('esmfold') && !params.pdb_dir ) {
        esmfold_out_ch = RUN_ESMFOLD(tool_input_fasta['esmfold'])
        esmfold_out_pub = esmfold_out_ch.esmfold_output
        foldseek_in_ch = esmfold_out_ch.foldseek_input.flatten()
    }

    def msa_dir // Create variable outside of if / else blocks to prevent 'No such variable error'
    if( tool_input_fasta.containsKey('boltz') && !params.pdb_dir ) {
        if ( !params.msa_dir ) {
            msa_ch = GENERATE_MSAS(tool_input_fasta['mmseqs2'])
            mmseqs_dummy_signal = msa_ch.collect().count()
            msa_dir = "$launchDir/results/$fastaBasename/colabfold_msas"
        }
        else {
            mmseqs_dummy_signal = Channel.of(1)
            msa_dir = params.msa_dir
        }
        boltz_fasta_msa_paths = tool_input_fasta['boltz']
            .combine(mmseqs_dummy_signal)
            .map { fasta, _ -> tuple(fasta, msa_dir, true) } // wait for MSA completion, then pass dummy value
        boltz_input_ch = WRITE_BOLTZ_YAML(boltz_fasta_msa_paths)
        boltz_out_ch = RUN_BOLTZ(boltz_input_ch)
        boltz_out_pub = boltz_out_ch.boltz_output
        foldseek_in_ch = boltz_out_ch.foldseek_input.flatten()
    }

    // Foldseek annotations using predicted structures //
    if( tool_input_fasta.containsKey('foldseek') ) {
        if ( params.pdb_dir ) {
            foldseek_in_ch = Channel.fromPath("${params.pdb_dir}/*.pdb", checkIfExists: true)
        }
        if ( params.foldseek.max_seqs_per_batch ) {
            batched_pdbs_ch = foldseek_in_ch.buffer( size: params.foldseek.max_seqs_per_batch, remainder: true )
        }
        else {
            batched_pdbs_ch = foldseek_in_ch.collect()
        }
        foldseek_out_ch = RUN_FOLDSEEK(batched_pdbs_ch)
        foldseek_annotated_ch = ANNOTATE_FOLDSEEK_HITS(foldseek_out_ch)
        // Merge unfiltered and filtered foldseek results into one file each
        foldseek_hits_unfiltered_ch = foldseek_annotated_ch.foldseek_unfiltered
            .collectFile(name: 'foldseek_hits_unfiltered.tsv',
                newLine: true,
                keepHeader: true,
                skip: 1
            )
        foldseek_hits_filtered_ch = foldseek_annotated_ch.foldseek_filtered
            .collectFile(name: 'foldseek_hits_filtered.tsv',
                newLine: true,
                keepHeader: true,
                skip: 1
            )
    }

    // Collect and process all predictions into single output file //
    compiled_annotations_ch = PROCESS_ALL_ANNOTATIONS(
        id_map_ch, 
        blast_hits_filtered_ch.ifEmpty('EMPTY'), 
        foldseek_hits_filtered_ch.ifEmpty('EMPTY'), 
        clean_out_ch.ifEmpty('EMPTY'),
        deepgose_out_ch.ifEmpty('EMPTY'),
        proteinfer_out_ch.ifEmpty('EMPTY'),
        protrek_annotated_ch.ifEmpty('EMPTY')
    )

    // Extract predicted enzymes and transporters //
    enzyme_transporter_ids_ch = EXTRACT_ENZYMES_TRANSPORTERS(
        compiled_annotations_ch.json
    )

    if( params.tools.LLM == true ) {
        if( params.LLM.llm_provider == 'anthropic' ){
            def claude_enzymes_out = LLM_REASONING_ENZYMES(
                jobname, 
                compiled_annotations_ch.json, 
                enzyme_transporter_ids_ch.enzymes
            )
            def claude_processed_out = PROCESS_CLAUDE(
                jobname,
                claude_enzymes_out.claude_output_raw,
                claude_enzymes_out.claude_protein_id_map
            )

            claude_prompts_ch = claude_enzymes_out.prompts
            claude_batch_id_ch = claude_enzymes_out.batch_id
            claude_output_raw_ch = claude_enzymes_out.claude_output_raw
            claude_output_short_tsv_ch = claude_processed_out.claude_out_tsv
            claude_output_extended_tsv_ch = claude_processed_out.claude_out_extended_tsv
        }
    }

    // Define channels to publish the inputs used for each tool.
    def blast_input_ch = tool_publish_input_fasta.get('blast', Channel.empty())
    def clean_input_ch = tool_publish_input_fasta.get('clean', Channel.empty())
    def deepgose_input_ch = tool_publish_input_fasta.get('deepgose', Channel.empty())
    def proteinfer_input_ch = tool_publish_input_fasta.get('proteinfer', Channel.empty())
    def protrek_input_ch = tool_publish_input_fasta.get('protrek', Channel.empty())
    def esmfold_input_ch = tool_publish_input_fasta.get('esmfold', Channel.empty())
    def mmseqs2_input_ch = tool_publish_input_fasta.get('mmseqs2', Channel.empty())

    publish:
    mapped_fasta = newids_fasta_ch
    protein_id_map = id_map_ch
    blast_input_fasta = blast_input_ch
    clean_input_fasta = clean_input_ch
    deepgose_input_fasta = deepgose_input_ch
    proteinfer_input_fasta = proteinfer_input_ch
    protrek_input_fasta = protrek_input_ch
    esmfold_input_fasta = esmfold_input_ch
    mmseqs2_input_fasta = mmseqs2_input_ch
    blast_results_unfiltered = blast_hits_unfiltered_ch
    blast_results_filtered = blast_hits_filtered_ch
    clean_results = clean_out_ch
    deepgose_results = deepgose_out_ch
    proteinfer_results = proteinfer_out_ch
    protrek_results = protrek_annotated_ch
    foldseek_results_unfiltered = foldseek_hits_unfiltered_ch
    foldseek_results_filtered = foldseek_hits_filtered_ch
    msas = msa_ch
    boltz_output = boltz_out_pub
    foldseek_structures = foldseek_in_ch
    compiled_annotations_tsv = compiled_annotations_ch.tsv
    compiled_annotations_json = compiled_annotations_ch.json
    enzyme_ids = enzyme_transporter_ids_ch.enzymes
    transporter_ids = enzyme_transporter_ids_ch.transporters
    claude_prompts = claude_prompts_ch
    claude_batch_id = claude_batch_id_ch
    claude_output_raw = claude_output_raw_ch
    claude_output_short_tsv = claude_output_short_tsv_ch
    claude_output_extended_tsv = claude_output_extended_tsv_ch
    
}

output {
    mapped_fasta {
        path { f -> "${fastaBasename}/processed_input" }
    }
    protein_id_map {
        path { f -> "${fastaBasename}/processed_input" }
    }
    blast_input_fasta {
        path { f -> f >> "${fastaBasename}/processed_input/blast_input.fasta" }
    }
    clean_input_fasta {
        path { f -> f >> "${fastaBasename}/processed_input/clean_input.fasta" }
    }
    deepgose_input_fasta {
        path { f -> f >> "${fastaBasename}/processed_input/deepgose_input.fasta" }
    }
    proteinfer_input_fasta {
        path { f -> f >> "${fastaBasename}/processed_input/proteinfer_input.fasta" }
    }
    protrek_input_fasta {
        path { f -> f >> "${fastaBasename}/processed_input/protrek_input.fasta" }
    }
    esmfold_input_fasta {
        path { f -> f >> "${fastaBasename}/processed_input/esmfold_input.fasta" }
    }
    mmseqs2_input_fasta {
        path { f -> f >> "${fastaBasename}/processed_input/mmseqs2_input.fasta" }
    }
    blast_results_unfiltered {
        path { f -> "${fastaBasename}/tool_predictions" }
    }
    blast_results_filtered {
        path { f -> "${fastaBasename}/tool_predictions" }
    }  
    clean_results {
        path { f -> "${fastaBasename}/tool_predictions" }
    }
    deepgose_results {
        path { f -> "${fastaBasename}/tool_predictions" }
    }
    proteinfer_results {
        path { f -> "${fastaBasename}/tool_predictions" }
    }
    protrek_results {
        path { f -> "${fastaBasename}/tool_predictions" }
    }
    foldseek_results_unfiltered {
        path { f -> "${fastaBasename}/tool_predictions" }
    }
    foldseek_results_filtered {
        path { f -> "${fastaBasename}/tool_predictions" }
    }
    msas {
        path { f -> "${fastaBasename}"}
    }
    boltz_output {
        path { f -> "${fastaBasename}/structures"}
    }   
    foldseek_structures {
        path { f -> "${fastaBasename}/structures" }
    }
    compiled_annotations_tsv {
        path { f -> "${fastaBasename}/tool_predictions" }
    }
    compiled_annotations_json {
        path { f -> "${fastaBasename}/tool_predictions" }
    }
    enzyme_ids {
        path { f -> "${fastaBasename}" }
    }
    transporter_ids {
        path { f -> "${fastaBasename}" }
    }
    claude_prompts {
        path { f -> "${fastaBasename}/claude" }
    }
    claude_batch_id {
        path { f -> "${fastaBasename}/claude" }
    }
    claude_output_raw {
        path { f -> "${fastaBasename}/claude" }
    }
    claude_output_short_tsv {
        path { f -> "${fastaBasename}/claude" }
    }
    claude_output_extended_tsv {
        path { f -> "${fastaBasename}/claude" }
    }
}
