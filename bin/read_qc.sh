#!/bin/bash -x
# shellcheck disable=SC2086
# shellcheck disable=SC2154

#set -e
set -u
set -o pipefail


RAW_FASTQ="raw_fastq"
QC_FASTQ="qc_fastq"
LOG_DIR="Logs"
STATS_DIR="Stats"

mkdir -p ${RAW_FASTQ} ${QC_FASTQ} ${LOG_DIR} ${STATS_DIR}

# Constant definitions for bbduk
trimQuality="${trimQuality:-30}"  # was 25
minLength=${minLength:-50}
kmer_value=${kmer_value:-23}
min_kmer_value=${min_kmer_value:-11}
adapterFile="adapters,phix"

# Thread / heap budget comes from what AWS Batch actually reserved for this
# task, not from a hardcoded constant. v3 pinned bbduk to -Xmx12g, so a retry
# at 32 GB still ran the JVM at 12 GB and hit the same OOM.
coreNum="${coreNum:-8}"
memGb="${memGb:-16}"
heapGb=$(( memGb * 85 / 100 ))
[ "${heapGb}" -lt 4 ] && heapGb=4

# Parallel gzip where the image provides it; plain gzip otherwise. Decompressing
# a 20 GB FASTQ is single-core-bound with zcat and is the slowest part of QC.
if command -v pigz >/dev/null 2>&1; then
  ZCAT="pigz -dc -p ${coreNum}"
  ZIP="pigz -p ${coreNum}"
else
  # No pigz in the image (true for nf-ninjamap:20220729115816). bgzip ships with
  # samtools/htslib, compresses multi-threaded, and its output is standard gzip
  # that gzip, bbtools and bowtie2 all read. Plain single-threaded gzip here made
  # read_qc ~3x slower than v3 on samples that need header de-duplication.
  ZCAT="gzip -dc"
  if command -v bgzip >/dev/null 2>&1; then
    ZIP="bgzip -@ ${coreNum} -c"
  else
    ZIP="gzip"
  fi
fi

echo "Starting to Process Sample: "${SAMPLE_NAME} > ${LOG_DIR}/bbduk.log.txt

# Raw fragment count. This is the only full pass over the raw FASTQ in the whole
# pipeline now; v3 did it here AND again inside bowtie2.sh.
totalReads=$(( $(${ZCAT} "${fastq1}" | wc -l ) / 4 ))

mv ${fastq1} ${RAW_FASTQ}/read1.fastq.gz
mv ${fastq2} ${RAW_FASTQ}/read2.fastq.gz

##################################################################################################
# check if there are duplicated headers in raw data
##################################################################################################
# randomly sample 5% reads
reformat.sh -Xmx${heapGb}g samplerate=0.05 sampleseed=123 fixheaders=t in=${RAW_FASTQ}/read1.fastq.gz  in2=${RAW_FASTQ}/read2.fastq.gz  out=${RAW_FASTQ}/sampled_10k_R1.fastq.gz out2=${RAW_FASTQ}/sampled_10k_R2.fastq.gz

# One pass over the sample yields both the total and the distinct header count.
# v3 decompressed the same file twice and piped through sort|uniq|wc -l.
read -r header1_count header2_count < <(
  ${ZCAT} ${RAW_FASTQ}/sampled_10k_R1.fastq.gz \
    | awk 'NR%4==1 { total++; if (!seen[$0]++) distinct++ } END { print total+0, distinct+0 }'
)

if [ "${header1_count}" = "${header2_count}" ]; then
  echo "No duplicated read headers found." >> ${LOG_DIR}/bbduk.log.txt
  # The duplicate check only samples 5% of R1, so this is "no duplicates seen".
  uniqueReads=${totalReads}
  mv ${RAW_FASTQ}/read1.fastq.gz ${RAW_FASTQ}/deduped_read1.fastq.gz
  mv ${RAW_FASTQ}/read2.fastq.gz ${RAW_FASTQ}/deduped_read2.fastq.gz
else
  echo "There are duplicated read headers. Deduplicating reads ....." >> ${LOG_DIR}/bbduk.log.txt
  # fix: dereplicate reads in raw fastq by headers
  # Compress inline instead of writing an uncompressed intermediate FASTQ and
  # re-reading it through reformat.sh.
  # The R1 pass also writes how many records it kept (= unique fragments, the
  # count v1 reported as Total_Fragments), so no extra pass is needed.
  ${ZCAT} ${RAW_FASTQ}/read1.fastq.gz \
    | awk -v cnt="${RAW_FASTQ}/unique_fragments.txt" '{if(NR%4==1) { if(!seen[$0]++) {kept++; print $0; getline; print $0; getline; print $0; getline; print $0;} } } END { print kept+0 > cnt }' \
    | ${ZIP} > ${RAW_FASTQ}/deduped_read1.fastq.gz
  uniqueReads=$(cat ${RAW_FASTQ}/unique_fragments.txt)
  ${ZCAT} ${RAW_FASTQ}/read2.fastq.gz \
    | awk '{if(NR%4==1) { if(!seen[$0]++) {print $0; getline; print $0; getline; print $0; getline; print $0;} } }' \
    | ${ZIP} > ${RAW_FASTQ}/deduped_read2.fastq.gz
  rm -f ${RAW_FASTQ}/read1.fastq.gz ${RAW_FASTQ}/read2.fastq.gz
fi

##################################################################################################
# Sampling reads based on the option
##################################################################################################
# Downsample reads to get results faster

if [ "$(echo "$sampleRate == 1" | bc)" -ne 1 ]; then
    echo "***Start downsampling reads($sampleRate)***"
    reformat.sh -Xmx${heapGb}g \
    samplerate=${sampleRate} \
    sampleseed=1772 \
    in="${RAW_FASTQ}/deduped_read1.fastq.gz" in2="${RAW_FASTQ}/deduped_read2.fastq.gz" \
    out="${RAW_FASTQ}/read1_sampled.fastq.gz" out2="${RAW_FASTQ}/read2_sampled.fastq.gz"
elif [ "$(echo "$sampleRate == 1" | bc)" -eq 1 ] && [ "$autoSampling" = true ]; then
    #R1_count=$(zcat ${RAW_FASTQ}/deduped_read1.fastq.gz| awk 'NR%4==1 {print $0}' | wc -l)
    R1_size=$(du -shD --block-size=1M "${RAW_FASTQ}/deduped_read1.fastq.gz" | cut -f 1)
    if [ $R1_size -gt 5102 ]; then # 5GB size threshold
        echo "***Start auto-downsampling reads to 50 million reads***"
        reformat.sh -Xmx${heapGb}g \
        samplereadstarget=50000000 \
        sampleseed=1772 \
        in="${RAW_FASTQ}/deduped_read1.fastq.gz" in2="${RAW_FASTQ}/deduped_read2.fastq.gz" \
        out="${RAW_FASTQ}/read1_sampled.fastq.gz" out2="${RAW_FASTQ}/read2_sampled.fastq.gz"
    else
        echo "***Use all input reads***"
        mv "${RAW_FASTQ}/deduped_read1.fastq.gz" "${RAW_FASTQ}/read1_sampled.fastq.gz"
        mv "${RAW_FASTQ}/deduped_read2.fastq.gz" "${RAW_FASTQ}/read2_sampled.fastq.gz"
    fi
else
     echo "***Use all input reads2***"
    mv "${RAW_FASTQ}/deduped_read1.fastq.gz" "${RAW_FASTQ}/read1_sampled.fastq.gz"
    mv "${RAW_FASTQ}/deduped_read2.fastq.gz" "${RAW_FASTQ}/read2_sampled.fastq.gz"
fi


# Use bbduk to trim reads, -eoom exits when out of memory

bbduk.sh -Xmx${heapGb}g -eoom \
    threads=${coreNum} \
    in1=${RAW_FASTQ}/read1_sampled.fastq.gz \
    in2=${RAW_FASTQ}/read2_sampled.fastq.gz \
    out1=${QC_FASTQ}/read1_trimmed.fastq.gz \
    out2=${QC_FASTQ}/read2_trimmed.fastq.gz \
    ref=${adapterFile} \
    ktrim=r \
    k=${kmer_value} \
    mink=${min_kmer_value} \
    hdist=1 tbo qtrim=rl \
    trimq=${trimQuality} \
    minlen=${minLength} \
    refstats=${STATS_DIR}/adapter_trimming_stats_per_ref.txt \
    >> ${LOG_DIR}/bbduk.log.txt 2>&1

# Reclaim the work directory before Nextflow stages outputs back to S3.
rm -rf ${RAW_FASTQ}

##################################################################################################
# Export fragment counts for downstream steps
##################################################################################################
# bbduk reports "Result: <n> reads (..%) <n> bases (..%)" where <n> counts both
# mates. Halve it to get fragments. Reading it out of the log avoids a third
# full decompression: v3 recomputed this in bowtie2.sh *and* in contam.sh, each
# with its own `zcat | wc -l` over the trimmed FASTQ.
readsAfterTrim=$(awk '/^Result:/ {gsub(/,/,"",$2); printf "%d", $2/2; exit}' ${LOG_DIR}/bbduk.log.txt)

if [ -z "${readsAfterTrim}" ] || [ "${readsAfterTrim}" -le 0 ] 2>/dev/null; then
  echo "Could not parse the bbduk Result line; counting the trimmed FASTQ directly." >> ${LOG_DIR}/bbduk.log.txt
  readsAfterTrim=$(( $(${ZCAT} "${QC_FASTQ}/read1_trimmed.fastq.gz" | wc -l ) / 4 ))
fi

printf "total_fragments\t%s\nunique_fragments\t%s\nfragments_after_trim\t%s\n" "${totalReads}" "${uniqueReads}" "${readsAfterTrim}" \
  > ${STATS_DIR}/read_counts.tsv

cat ${STATS_DIR}/read_counts.tsv
