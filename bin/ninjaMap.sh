#!/bin/bash -x
# shellcheck disable=SC2086
# shellcheck disable=SC2154

#set -e
set -u
set -o pipefail


BOWTIE2_BAM=$1
BOWTIE2_BAI=$2

referenceNameFile=${STRAIN_MAP_FILENAME}

STATS_DIR="Stats"
LOG_DIR="Logs"
NINJA_OUTPUT="ninjaMap"

mkdir -p ${STATS_DIR} ${NINJA_OUTPUT} ${LOG_DIR}

coreNum="${coreNum:-8}"
ninjaAudit="${ninjaAudit:-true}"

# Exclude Reads Overlapping BED Regions
# -n -> true if string is not empty
if [ -n "${mask_bed}" ]; then
  echo "Enabling the genome masking option ${mask_bed}"
  bed_option="-bed ${mask_bed}"
  wc -l ${mask_bed}
  head ${mask_bed}
  echo "${bed_option}"
else
  bed_option=""
fi

  # check if adding -coverage option
if [ ${coverage} -eq 1 ]; then
  echo "Enabling the full coverage output"
  cov_option="-coverage"
else
  cov_option=""
fi

if [ "${ninjaAudit}" = "true" ]; then
  audit_option=""
else
  audit_option="-no-audit"
fi

# get bam file size
bamSizeCheck=$(stat -c %s "${BOWTIE2_BAM}")

all_mapped_reads=2
# 100k?
if [ $bamSizeCheck -lt 100000 ]; then
    samtools flagstat "${BOWTIE2_BAM}" > "${LOG_DIR}/Alignment-stat.txt"
    all_mapped_reads=`grep "mapped ("  "${LOG_DIR}/Alignment-stat.txt" | head -1 | cut -d " " -f 1`
fi

# make sure the number of aligned reads > 1
if [ $all_mapped_reads -gt 1 ]; then
    # -threads is what pysam uses for BGZF decompression of the input BAM and
    # compression of the optional singular/escrow BAMs. v3 exported coreNum but
    # never passed it, so this step decoded a multi-GB BAM on a single core
    # while holding 8 reserved vCPUs idle.
    #
    # -tmpdir holds the SQLite alignment spool and the audit totals; both are
    # random-access heavy, so they must sit on node-local disk. The root is
    # $ninjaTmpRoot if set, else $TMPDIR, else the task directory:
    #   - Sherlock/Slurm: TMPDIR=/tmp is the node's local SSD, and Nextflow
    #     passes TMPDIR into the container. The task directory is on $SCRATCH
    #     (Lustre); spooling there made this step 7-17% slower than v3.
    #   - AWS Batch: TMPDIR is normally unset and the task directory is the
    #     instance's local volume.
    # mktemp gives each task its own directory, since several tasks can share
    # a node's /tmp.
    ninja_tmp=$(mktemp -d "${ninjaTmpRoot:-${TMPDIR:-$PWD}}/ninja_tmp.XXXXXX")
    echo "ninjaMap spool directory: ${ninja_tmp}"

    ninjaMap_parallel.py \
    -bam ${BOWTIE2_BAM} \
    -bin ${referenceNameFile} \
    -outdir ${NINJA_OUTPUT} \
    -threads ${coreNum} \
    -tmpdir "${ninja_tmp}" \
    ${cov_option} \
    ${audit_option} \
    -msv ${singular_vote} \
    -prefix ${OUTPUT_PREFIX} \
    ${bed_option}
    ninja_status=$?

    rm -rf "${ninja_tmp}"
    # The script runs without set -e, so propagate ninjaMap_parallel.py's
    # status explicitly; otherwise a failed run would exit with rm's 0.
    exit ${ninja_status}
else
    mkdir -p ninjaMap
    touch "ninjaMap/${OUTPUT_PREFIX}.ninjaMap.abundance.csv"
    exit 0
fi
