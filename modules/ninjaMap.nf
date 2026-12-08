/*
 * Run NinjaMap
 */
process ninjaMap_abundance {
    tag "$sample"
    container  params.container
    label 'ninja'

    publishDir path: { "${params.output_path}/${params.db}/${params.project}/${sample}" }, mode:'copy'
    //publishDir path: { "${params.output_path}/${params.db}/${params.project}/${sample}/" }, mode:'copy', pattern: "ninjaMap/*.ninjaMap.votes.csv.gz"
    //publishDir path: { "${params.output_path}/${params.db}/${params.project}/${sample}/debug/" }, mode:'copy', pattern: "*.csv"

    input:
    tuple val(sample), path(bam), path(bai)
    path (binmap) // Required input, use 'path'
    path ch_mask

    output:
    tuple val(sample), path("ninjaMap/${sample}.ninjaMap.abundance.csv"), optional: true, emit: abundance
    // The entire tuple must be optional or not optional
    tuple val(sample), path("ninjaMap/${sample}.singular.bam"), path("ninjaMap/${sample}.escrow.bam"), optional: true, emit: abundance_coverage
    path "ninjaMap/*.ninjaMap.votes.csv.gz", optional: true
    path "ninjaMap/*.csv", optional: true

    script:
    def mask_option = ch_mask ? "${ch_mask}" : ""

    """
    export sampleRate="${params.sampleRate}"
    export coreNum="${task.cpus}"
    export memPerCore="${params.memPerCore}"
    export coverage="${params.coverage}"
    export REFDBNAME="${params.db_prefix}"
    export STRAIN_MAP_FILENAME="${binmap}"
    export trimQuality="${params.minQuality}"
    export minLength="${params.minLength}"
    export debug="${params.debug}"
    export ref_db="${params.ref_db_path}"
    export singular_vote="${params.min_singular_vote}"
    export mask_bed="${mask_option}"
    export OUTPUT_PREFIX="${sample}"
    export ninjaAudit="${params.ninja_audit.toString().toLowerCase() != 'false'}"
    bash ninjaMap.sh $bam $bai
    """
}

/*
 * General (unfiltered) per-genome coverage from the full alignment
 */
process ninjaMap_coverage_general {
    tag "$SAMPLE_NAME"
    container  params.container
    label 'coverage'

    //publishDir path: { "${params.output_path}/${params.db}/${params.project}/${SAMPLE_NAME}/debug/" }, mode:'copy'

    input:
    tuple val(SAMPLE_NAME), path(bam), path(bai)
    path (REF)
    // Precomputed once by prepare_reference instead of per sample.
    tuple path(ninja_genomes), path(genome_list)

    output:
    tuple val(SAMPLE_NAME), path("${SAMPLE_NAME}_summary_coverage.tsv"), emit: coverage

    script:
    """
    export coreNum="${task.cpus}"
    coverage.sh $SAMPLE_NAME $bam $bai $REF $ninja_genomes $genome_list
    """
}

process ninjaMap_merge_abundance_table{

    tag "$SAMPLE_NAME"
    container  params.container
    label 'tiny'

    publishDir path: { "${params.output_path}/${params.db}/${params.project}/${SAMPLE_NAME}/ninjaMap" }, mode:'copy'

    input:
    // NO optional input file
    tuple val(SAMPLE_NAME), path(abundance), path(summary_coverage)

    output:
    tuple val(SAMPLE_NAME), path("${SAMPLE_NAME}.ninjaMap.abundance.csv"), emit: abundance
    //path ("merged_output.csv")

    script:
    """
    merge_abundance_table.py $SAMPLE_NAME $abundance $summary_coverage
    """
}
