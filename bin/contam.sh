#!/bin/bash -x
# shellcheck disable=SC2086
# shellcheck disable=SC2154

#set -e
set -u
set -o pipefail

bam=$1
bai=$2

# From the Batch reservation, not /proc/cpuinfo. See bowtie2.sh for why.
coreNum="${coreNum:-16}"
checkHuman="${checkHuman:-true}"
checkMouse="${checkMouse:-true}"
forceCheck="${forceCheck:-false}"

LOG_DIR="Logs"
DOWNLOAD_DB="DB"

mkdir -p ${LOG_DIR} ${DOWNLOAD_DB}

# Counted once in read_qc and passed through, instead of a third full
# decompression of the trimmed FASTQ.
readsAfterTrim=$(awk '$1=="fragments_after_trim" {print $2}' "${readCounts}")

#uniqueReads=$(($(samtools view -c -F 0x900 ${bam})/2))
uniqueReads=$( samtools flagstat -@ ${coreNum} ${bam} | awk 'NR == 7 {print $1}' )
echo "uReads: ${uniqueReads}"

if [ "${readsAfterTrim}" -gt 0 ]; then
    alignmentRate=$(( uniqueReads * 100 / readsAfterTrim ))
else
    alignmentRate=0
fi
echo "alignmentRate: ${alignmentRate}"

# v3 evaluated the same `alignmentRate < thres` test twice, and never consulted
# params.check_human / params.check_mouse inside the script at all - they only
# gated the whole process, and only when BOTH were true. The documented "force
# to check regardless of the alignment rate" behaviour was therefore
# unreachable. It is now --force_contam_check.
if [ "${forceCheck}" = "true" ] || [ ${alignmentRate} -lt $thres ]; then
    runCheck=true
else
    runCheck=false
fi

echo "SAMPLE_NAME,Host_Contaminant,Total_mapped_reads,Mapped_rate(%),Total_mapped_paired_reads,Mapped_Paired_rate(%)" > ${LOG_DIR}/Host_Contaminants_stats.csv

################################################################################
# Align against one host genome and record the mapping statistics.
#
# v3 wrote an uncompressed SAM to disk, converted it to an unsorted BAM, then
# ran flagstat over that BAM - three full passes, and for a deeply sequenced
# sample the SAM alone can be hundreds of GB on the task volume. Neither file is
# a declared output; only flagstat's numbers are used. Streaming bowtie2 straight
# into flagstat writes nothing but the stats file.
################################################################################
host_stats() {
    local label=$1
    local db_dir=$2
    local index=$3
    local stat_file="${LOG_DIR}/${label}_contamination-stat.txt"

    # Fail loudly rather than reporting nothing.
    #
    # v3 (and the first cut of this rewrite) captured the flagstat numbers with
    # `grep | cut` in a command substitution and appended them unchecked. When
    # the index was not actually reachable - which is exactly what happens if
    # the EFS share is not mounted into the container - bowtie2 died instantly,
    # flagstat produced nothing, every variable came back empty and the task
    # still exited 0, publishing a row of blank fields that looks like a
    # measurement. A missing host index is a configuration error, not a result.
    # Match BOTH index formats. bowtie2 writes a small index as .bt2 and a
    # large one (>4 Gbp, or built with --large-index) as .bt2l, and resolves
    # either transparently from the same -x prefix. On this EFS share the human
    # index is .bt2 and the mouse index is .bt2l, so a glob for .bt2 alone
    # rejects a perfectly good mouse index.
    if ! compgen -G "${db_dir}/${index}*.bt2" > /dev/null 2>&1 \
       && ! compgen -G "${db_dir}/${index}*.bt2l" > /dev/null 2>&1; then
        echo "ERROR: no bowtie2 index at ${db_dir}/${index}*.bt2[l]" >&2
        echo "       ref_db_path=${ref} - is the EFS share mounted into the task" >&2
        echo "       container? See aws.batch.volumes in conf/aws_batch.config." >&2
        echo "       To run without the host check, pass --check_human false" >&2
        echo "       --check_mouse false." >&2
        return 1
    fi

    bowtie2 -p ${coreNum} -x "${db_dir}/${index}" -1 "${read1}" -2 "${read2}" \
        2>> "${LOG_DIR}/${label}_bowtie2.log.txt" \
        | samtools flagstat -@ 2 - > "${stat_file}"

    if [ ! -s "${stat_file}" ]; then
        echo "ERROR: ${label} alignment produced no flagstat output" >&2
        tail -20 "${LOG_DIR}/${label}_bowtie2.log.txt" >&2 || true
        return 1
    fi

    local mapped_reads mapped_rate mapped_paired_reads mapped_paired_rate
    mapped_reads=$(grep "mapped ("  "${stat_file}" | head -1 | cut -d " " -f 1)
    mapped_rate=$(grep "mapped ("  "${stat_file}" | head -1 | cut -d "%" -f 1 | cut -d"(" -f 2)
    mapped_paired_reads=$(grep "paired ("  "${stat_file}" | head -1 | cut -d " " -f 1)
    mapped_paired_rate=$(grep "paired ("  "${stat_file}" | head -1 | cut -d "%" -f 1 | cut -d"(" -f 2)

    if [ -z "${mapped_reads}" ] || [ -z "${mapped_paired_reads}" ]; then
        echo "ERROR: could not parse flagstat output for ${label}:" >&2
        cat "${stat_file}" >&2
        return 1
    fi

    echo "${SAMPLE_NAME},${label},${mapped_reads},${mapped_rate},${mapped_paired_reads},${mapped_paired_rate}" \
        >> ${LOG_DIR}/Host_Contaminants_stats.csv
}

if [ "${checkHuman}" = "true" ]; then
    if [ "${runCheck}" = "true" ]; then
        ln -sfn ${ref}/human ${DOWNLOAD_DB}/GRCh38
        host_stats Human "${DOWNLOAD_DB}/GRCh38" human
    else
        echo "${SAMPLE_NAME},Human,0,0,0,0" >> ${LOG_DIR}/Host_Contaminants_stats.csv
    fi
fi

if [ "${checkMouse}" = "true" ]; then
    if [ "${runCheck}" = "true" ]; then
        ln -sfn ${ref}/mouse ${DOWNLOAD_DB}/GRCm39
        host_stats Mouse "${DOWNLOAD_DB}/GRCm39" mouse
    else
        echo "${SAMPLE_NAME},Mouse,0,0,0,0" >> ${LOG_DIR}/Host_Contaminants_stats.csv
    fi
fi
