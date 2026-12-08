#!/usr/bin/env nextflow

nextflow.enable.dsl=2

include { printParams; get_software_versions } from './modules/house_keeping'
include { prepare_reference; read_qc; bowtie2_alignment } from './modules/pre_processing'
include { ninjaMap_abundance; ninjaMap_coverage_general; ninjaMap_merge_abundance_table } from './modules/ninjaMap'
include { ninjaMap_contam; ninjaMap_coverage_debug; ninjaMap_coverage; ninjaMap_debug; aggregate_ninjaMap; ninjaMap_complete } from './modules/post_processing'

// Function which prints help message text
def helpMessage() {
    log.info"""
    Run NinjaMap pipeline against a specific database

    Required Arguments:
      --seedfile      file      a csv file containing sample name, read1 and read2
      --db            db_name   NinjaMap database name
      --db_prefix     db_prefix NinjaMap database prefix
      --db_path       db_path   NinjaMap database path
      --output_path   path      Output s3 path

    Options:
      --sampleRate    num   Sampling rate (0-1)
      --memPerCore    num   Memory per core (e.g., 2G)
      --coverage      num   Outputting singular & escrow coverage and depth (0 or 1, default 1)
      --minQuality    num   Regions with average quality BELOW this will be trimmed
      --minLength     num   Reads shorter than this after trimming will be discarded
      --debug         num   enable debug mode to generate singular bam files (0 or 1, default 0)
      --ninja_audit   bool  Run the independent voter audit (default true)
      --publish_unmapped bool  Publish non-concordant read pairs (default true)
      --force_contam_check bool  Check hosts even above --alignmentThres (default false)
      -profile        docker  run locally

    Note: thread counts come from the resources AWS Batch reserved for each task
    (task.cpus), not from --coreNum. Resize a step by editing the matching
    `withLabel:` block in nextflow.config.

    """.stripIndent()
}

def validateParams() {
    if (!params.seedfile) {
        error "Missing the seed file (--seedfile)"
    }

    if (params.output_path == "null") {
        error "Missing the output path"
    }

    if (params.db == "null") {
        error "Missing the a database name"
    }

    if (params.db_prefix == "null") {
        error "Missing the database prefix"
    }

    // coverage must be enabled if enabling the debug mode
    if (params.debug && !params.coverage) {
        error "The coverage option must be set to 1 if enabling the debug option"
    }

    if (params.coreNum) {
        log.warn "--coreNum is ignored in v4; thread counts follow task.cpus. Resize the withLabel blocks in nextflow.config instead."
    }
}

// The pipeline proper. Nextflow's strict syntax (24.10+) does not allow
// statements at the top level of a script, so parameter validation and channel
// construction live inside a workflow body. This is valid in every DSL2 release.
workflow NINJAMAP {

  validateParams()

  seedfile_ch  = Channel
      .fromPath(params.seedfile)
      .ifEmpty { error "Cannot find any seed file matching: ${params.seedfile}." }
      .splitCsv(header: ['sampleName', 'R1', 'R2'], sep: ',', skip: 1)
      .filter { row -> row.sampleName && !row.sampleName.trim().startsWith('#') }
      .map{ row -> tuple(row.sampleName, row.R1, row.R2)}
     // .filter { sampleName, R1, R2 -> !sampleName.toLowerCase().contains("negctrl") }

  db_ch = Channel
        .fromPath("${params.db_path}/${params.db}/db/bowtie2_index/*")
        .ifEmpty { error "Cannot find the ninjaMap DB index files: ${params.db}" }

  fna_ch = Channel
        .fromPath("${params.db_path}/${params.db}/db/*.fna")
        .ifEmpty { error "Cannot find the ninjaMap DB geneome file: ${params.db}" }

  binmap_ch = Channel
        .fromPath("${params.db_path}/${params.db}/db/*.ninjaIndex.binmap.csv")
        .ifEmpty { error "Cannot find the ninjaMap DB binmap file: ${params.db}" }

  ch_mask = params.mask ? Channel.fromPath(params.mask) : Channel.empty()

  printParams()
  get_software_versions()

  // Collect the shared reference inputs once into value channels so they
  // broadcast to every sample instead of being re-forked per consumer.
  fna_all_ch    = fna_ch.collect()
  binmap_all_ch = binmap_ch.collect()
  mask_all_ch   = ch_mask.collect().ifEmpty([])

  // Index the reference FASTA and derive the contig->genome tables once per
  // run, then broadcast. v3 re-ran `samtools faidx` on the whole multi-FASTA
  // and rebuilt DBGenomeNameList.txt inside every coverage task of every
  // sample, which is identical work repeated once per sample.
  // prepare_reference is fed from a value channel (fna_all_ch), so its output is
  // already a value channel and broadcasts to every sample without being
  // drained by the first consumer.
  prepare_reference(fna_all_ch)
  ref_tables_ch = prepare_reference.out.tables

  seedfile_ch | read_qc

  // v3 joined the raw seedfile back in here, which staged the *raw* R1 and R2
  // FASTQ (frequently tens of GB) into every alignment task. R2 was never read
  // at all, and R1 was used only for `zcat | wc -l` to recount the raw reads
  // that read_qc had already counted. read_qc now emits those counts as a few
  // bytes of TSV, so the raw FASTQ no longer enters this step.
  bowtie2_alignment(db_ch.toSortedList(),
                    read_qc.out.qc_fastq_ch.join(read_qc.out.counts_ch, by: 0))

  // debugging: print the channel
  //bowtie2_alignment.out.bam_ch.view { sample, bam, bai ->
  //  "Sample: $sample | bam: $bam  | bai: $bai"
 // }


  ninjaMap_abundance(bowtie2_alignment.out.bam_ch, binmap_all_ch, mask_all_ch)
  ninjaMap_coverage_general(bowtie2_alignment.out.bam_ch, fna_all_ch, ref_tables_ch)
  ninjaMap_merge_abundance_table(ninjaMap_abundance.out.abundance.join(ninjaMap_coverage_general.out.coverage, by: 0))

  ninjaMap_contam(read_qc.out.qc_fastq_ch
                    .join(read_qc.out.counts_ch, by: 0)
                    .join(bowtie2_alignment.out.bam_ch, by: 0))

  if(params.coverage){
    ninjaMap_coverage(ninjaMap_abundance.out.abundance_coverage.join(ninjaMap_merge_abundance_table.out.abundance, by: 0), fna_all_ch, ref_tables_ch)
    if(params.debug){
      ninjaMap_debug(ninjaMap_abundance.out.abundance_coverage.join(ninjaMap_merge_abundance_table.out.abundance, by: 0), fna_all_ch, ref_tables_ch)
    }
    ninjaMap_complete(ninjaMap_coverage.out.abundance)
  }else{
    ninjaMap_complete(ninjaMap_merge_abundance_table.out.abundance)
  }

  aggregate_ninjaMap(ninjaMap_complete.out.txt.toSortedList())
}

workflow {
  // An if/else rather than an early `return`, which a workflow body does not
  // allow, or `exit()`, whose availability depends on the Nextflow version.
  if (params.help) {
      helpMessage()
  }
  else {
      NINJAMAP()
  }
}

// The completion summary now lives in nextflow.config under `workflow.onComplete`.
// A bare top-level `workflow.onComplete { ... }` block is a statement, which the
// strict parser rejects, and registering it from inside the workflow body leaves
// `workflow` unresolvable within the closure.
