/*
 * Index the reference FASTA and build the contig -> genome lookup tables once
 * per run. v3 repeated `samtools faidx` over the whole multi-FASTA plus the
 * sort/uniq of genome names inside ninjaMap_coverage_general, ninjaMap_coverage
 * and ninjaMap_debug, for every sample.
 */
process prepare_reference {

    tag  params.db
    container  params.container
    label 'small'

    storeDir "${params.output_path}/${params.db}/reference_tables"

    input:
    path (REF)

    output:
    tuple path("Ninja.genomes"), path("DBGenomeNameList.txt"), emit: tables

    script:
    """
    samtools faidx ${REF}
    cut -f1,2 ${REF}.fai > Ninja.genomes
    # LC_ALL=C so the genome order matches the byte-order sort that
    # ninjaMap_parallel.py uses for the abundance table. Under a non-C locale
    # the two can diverge on names containing underscores or mixed case.
    cut -f1 Ninja.genomes | sed 's/_Node.*//' | LC_ALL=C sort -u > DBGenomeNameList.txt
    """
}

/* short read QC */
process read_qc{

    tag "$sample"
    container  params.container
    label 'qc'

    publishDir path: { "${params.output_path}/${params.db}/${params.project}/${sample}/" }, mode:'copy', pattern: "Logs/bbduk.log.txt"
    publishDir path: { "${params.output_path}/${params.db}/${params.project}/${sample}/" }, mode:'copy', pattern: "Stats/adapter_trimming_stats_per_ref.txt"

    input:
    tuple val(sample), path(R1), path(R2)

    output:
    tuple val(sample), path("qc_fastq/read1_trimmed.fastq.gz"), path("qc_fastq/read2_trimmed.fastq.gz"), emit: qc_fastq_ch
    // Raw and post-trim fragment counts, so that bowtie2_alignment and
    // ninjaMap_contam do not each have to decompress a FASTQ again to get them.
    tuple val(sample), path("Stats/read_counts.tsv"), emit: counts_ch
    path  "Logs/bbduk.log.txt"
    path  "Stats/adapter_trimming_stats_per_ref.txt"

    script:
    """
    export sampleRate="${params.sampleRate}"
    export trimQuality="${params.minQuality}"
    export minLength="${params.minLength}"
    export fastq1="${R1}"
    export fastq2="${R2}"
    export SAMPLE_NAME="${sample}"
    export autoSampling="${params.auto_sampling}"
    export coreNum="${task.cpus}"
    export memGb="${task.memory.toGiga()}"

    read_qc.sh
    """
}


/*
*	Align each filtered sample to each strain
*/

process bowtie2_alignment {

    tag "$sample"
    container params.container
    label 'align'

    publishDir path: { "${params.output_path}/${params.db}/${params.project}/${sample}/" }, mode:'copy'

	//publishDir path: { "${params.output_path}/${params.db}/${params.project}/${sample}/" }, mode:'copy', pattern: "bowtie2/*.{bam,bai,gz}"
    //publishDir path: { "${params.output_path}/${params.db}/${params.project}/${sample}/" }, mode:'copy', pattern: "Logs/read_mapping.log.txt"
    //publishDir path: { "${params.output_path}/${params.db}/${params.project}/${sample}/" }, mode:'copy', pattern: "Stats/read_accounting.csv"

    input:
    path "dir/*"   // entire bowtie2_index directory
	tuple val(sample), path(fq1), path(fq2), path(counts)

    output:
    tuple val(sample), path("bowtie2/${sample}.sortedByCoord.bam"), path("bowtie2/${sample}.sortedByCoord.bam.bai"), optional: true, emit: bam_ch
    tuple val(sample), path("bowtie2/${sample}_unmapped_include_overlap_R1.fastq.gz"), path("bowtie2/${sample}_unmapped_include_overlap_R2.fastq.gz"), optional: true
    path "Logs/read_mapping.log.txt", optional: true
    path "Stats/read_accounting.csv", optional: true

    script:
    """
    export SAMPLE_NAME="${sample}"
    export coreNum="${task.cpus}"
    export memGb="${task.memory.toGiga()}"
    export memPerCore="${params.memPerCore}"
    export REFDBNAME="${params.db_prefix}"
    export readCounts="${counts}"
    export publishUnmapped="${params.publish_unmapped.toString().toLowerCase() != 'false'}"

    bowtie2.sh dir $fq1 $fq2
    """
}
