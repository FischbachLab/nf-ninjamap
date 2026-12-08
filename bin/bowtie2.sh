#!/bin/bash -x
# shellcheck disable=SC2086
# shellcheck disable=SC2154

#set -e
set -u
set -o pipefail

# Threads come from what AWS Batch reserved for this task.
#
# v3 computed `mycpu = $(grep -c ^processor /proc/cpuinfo) - 2`. Inside a Batch
# container /proc/cpuinfo reports every core on the *host* instance, not the
# vCPUs reserved for the job. When Batch packs several jobs onto one large
# instance each job sized itself to the whole machine, oversubscribing the host
# by a large factor and slowing every job on it. It also silently ignored
# params.coreNum, which the process exported but never used.
coreNum="${coreNum:-16}"
memGb="${memGb:-32}"
maxInsert="${maxInsert:-3000}"
maxAlignments="${maxAlignments:-200}"
publishUnmapped="${publishUnmapped:-true}"

DB=$1
fastq1=$2
fastq2=$3

OUTPUTDIR="tmp"
LOG_DIR="Logs"
STATS_DIR="Stats"

BOWTIE2_OUTPUT="bowtie2"
LOCAL_DB_PATH="reference"
TMP_OUTPUTS="tmp"
OUTPUT_PREFIX="${SAMPLE_NAME}.sortedByCoord"
BOWTIE2_DB="${LOCAL_DB_PATH}/bowtie2_index"

mkdir -p ${LOG_DIR} ${BOWTIE2_DB} ${BOWTIE2_OUTPUT} ${LOCAL_DB_PATH} ${TMP_OUTPUTS} ${STATS_DIR}

# Symlink the staged index instead of copying it. Nextflow has already placed
# the index in the task directory; v3's `cp -r` made a second multi-GB copy on
# the task's EBS volume, costing both time and disk.
for f in ${DB}/*; do
  [ -e "$f" ] || continue
  ln -sf "$(readlink -f "$f")" "${BOWTIE2_DB}/$(basename "$f")"
done

# Copy genome reference over  ${params.db_path}/${params.db}/db/
# Check the reference location compgen -G "/path/to/dir/*" > /dev/null
if [ -n "$(ls -A ${BOWTIE2_DB})" ]
then
	echo "Bowtie2 index files are available" > ${LOG_DIR}/read_mapping.log.txt
else
  echo "Copying hCom2 index files from the external URL" >> ${LOG_DIR}/read_mapping.log.txt
  DBPATH="https://zenodo.org/record/7872423/files/hCom2_20221117.ninjaIndex.tar.gz"
  wget $DBPATH -P ${LOCAL_DB_PATH}/
  tar -xzvf ${LOCAL_DB_PATH}/hCom2_20221117.ninjaIndex.tar.gz  -C ${LOCAL_DB_PATH}/
  mv ${LOCAL_DB_PATH}/HCom2_20221117/db/* ${LOCAL_DB_PATH}/
fi

# Split the reservation between bowtie2 and the samtools stages that consume its
# output. bowtie2 is the bottleneck, so it keeps most of the cores.
sortThreads=$(( coreNum / 4 ))
[ "${sortThreads}" -lt 1 ] && sortThreads=1
alnThreads=$(( coreNum - sortThreads ))
[ "${alnThreads}" -lt 1 ] && alnThreads=1
# samtools sort -m is per thread; keep the total under half the task memory so
# the two piped sorts plus bowtie2 itself cannot add up to an OOM kill.
sortMemMb=$(( memGb * 1024 / 4 / sortThreads ))
[ "${sortMemMb}" -lt 256 ] && sortMemMb=256

if [ "${publishUnmapped}" = "true" ]; then
  unmappedOpt="--un-conc-gz ${BOWTIE2_OUTPUT}/${SAMPLE_NAME}_unmapped_include_overlap_R%.fastq.gz"
else
  unmappedOpt=""
fi

# bowtie2 alignment returning multiple alignments and using longer max insert size limites
# output samtools bam file with only properly aligned paired reads.
# added(05/30/2024): output paired-end reads that fail to align concordantly.
#
# v3 piped `samtools view -o file -` into `tee -a logfile`. Because -o sends the
# BAM to the file, nothing reached the pipe and the log entry was always empty.
# The alignment summary bowtie2 writes on stderr is what is actually wanted, so
# capture that instead.
#
# The whole chain is streamed: v3 wrote an unsorted intermediate BAM to disk and
# read it back. Writing name-sorted records straight out of bowtie2 removes one
# full read+write of the largest file in the pipeline.
bowtie2 \
    --very-sensitive \
    -X ${maxInsert} \
    -k ${maxAlignments} \
    --threads ${alnThreads} \
    -x ${LOCAL_DB_PATH}/bowtie2_index/${REFDBNAME} \
    --no-mixed \
    --no-discordant \
    --end-to-end \
    --no-unal \
    ${unmappedOpt} \
    -1 ${fastq1} \
    -2 ${fastq2} \
    2>> ${LOG_DIR}/read_mapping.log.txt | \
samtools sort \
    -n \
    -@ ${sortThreads} \
    -m ${sortMemMb}M \
    -T ${OUTPUTDIR}/nsort \
    -O BAM \
    - | \
samtools fixmate \
    -O BAM \
    -cm \
    - - | \
samtools sort \
    -@ ${sortThreads} \
    -m ${sortMemMb}M \
    -T ${OUTPUTDIR}/csort \
    -o ${BOWTIE2_OUTPUT}/${OUTPUT_PREFIX}.bam

samtools index -@ ${coreNum} ${BOWTIE2_OUTPUT}/${OUTPUT_PREFIX}.bam

# Tabulate read count
#
# v3 recomputed both of these here with `zcat | wc -l`: the raw R1 (which had to
# be staged from S3 into this task purely for that purpose) and the trimmed R2.
# read_qc already counted both, so they arrive as a two-line TSV.
totalReads=$(awk '$1=="total_fragments" {print $2}' "${readCounts}")
readsAfterTrim=$(awk '$1=="fragments_after_trim" {print $2}' "${readCounts}")
# Unique_Fragments: pairs left after read_qc drops duplicated read headers
# (v1's Total_Fragments). "NA" if read_counts.tsv predates this field, e.g. a
# -resume over a cached read_qc task.
uniqueFrags=$(awk '$1=="unique_fragments" {print $2}' "${readCounts}")
uniqueFrags=${uniqueFrags:-NA}

# Not working on duplicated reads using flagstat instead
#uniqueReads=$( samtools view -f 0x40 ${BOWTIE2_OUTPUT}/${OUTPUT_PREFIX}.bam | cut -f1 | sort -u | wc -l )
uniqueReads=$( samtools flagstat -@ ${coreNum} ${BOWTIE2_OUTPUT}/${OUTPUT_PREFIX}.bam | awk 'NR == 7 {print $1}' )

# Unique_Fragments goes last so positional readers of the first four columns
# keep working.
echo 'Sample_Name,Total_Fragments,Fragments_After_Trim,Fragments_Aligned,Unique_Fragments' > ${STATS_DIR}/read_accounting.csv
echo ${SAMPLE_NAME}','${totalReads}','${readsAfterTrim}','${uniqueReads}','${uniqueFrags} >> ${STATS_DIR}/read_accounting.csv

# Drop scratch before Nextflow stages outputs back to S3.
rm -rf ${TMP_OUTPUTS} ${LOCAL_DB_PATH}
