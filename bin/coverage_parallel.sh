#!/bin/bash -x
# shellcheck disable=SC2086
# shellcheck disable=SC2154

#set -e
set -u
set -o pipefail

# --- Coverage Processing Script ---
# Computes singular and escrow coverage/depth and merges them into the
# abundance table.

# --- Configuration & Input ---
: "${in_abundance:?in_abundance is not set}"
: "${singular_bam:?singular_bam is not set}"
: "${escrow_bam:?escrow_bam is not set}"
: "${REF:?REF variable is not set}"
: "${SAMPLE_NAME:?SAMPLE_NAME variable is not set}"

NINJA_OUTPUT="."
GENOME_COV_OUTPUT="."

# From the Batch reservation. v3 used `grep -c ^processor /proc/cpuinfo`, which
# inside a Batch container reports the whole host instance. GNU parallel was
# then told to run that many jobs, so a task holding 8 vCPUs on a 64-core box
# launched 64 concurrent bedtools/awk pipelines.
coreNum="${coreNum:-8}"
memGb="${memGb:-16}"

sortMemMb=$(( memGb * 1024 / 2 / coreNum ))
[ "${sortMemMb}" -lt 256 ] && sortMemMb=256

echo "=== Starting Coverage Processing ==="
echo "Using ${coreNum} cores for parallel processing"

# Precomputed once per run by prepare_reference. v3 re-ran `samtools faidx` on
# the full multi-FASTA here, in ninjaMap_coverage_general and in
# debug_parallel.sh, separately for every sample.
NINJA_GENOMES="${ninjaGenomes:-Ninja.genomes}"
GENOME_LIST="${genomeList:-DBGenomeNameList.txt}"

if [ ! -s "${NINJA_GENOMES}" ] || [ ! -s "${GENOME_LIST}" ]; then
    echo "Reference tables not supplied; building them locally."
    samtools faidx ${REF}
    cut -f1,2 ${REF}.fai > Ninja.genomes
    cut -f1 Ninja.genomes | sed 's/_Node.*//' | sort -u > DBGenomeNameList.txt
    NINJA_GENOMES="Ninja.genomes"
    GENOME_LIST="DBGenomeNameList.txt"
fi

echo "Processing $(wc -l < ${GENOME_LIST}) genomes"

# `sort --parallel` is GNU coreutils only; probe once rather than assume.
if sort --parallel=2 /dev/null >/dev/null 2>&1; then
    SORT_OPTS="-S ${sortMemMb}M --parallel=${coreNum}"
else
    SORT_OPTS="-S ${sortMemMb}M"
fi

################################################################################
# Compute per-genome coverage and depth for one BED file.
#
# v3 ran one `calculate_coverage_for_genome` process per genome under GNU
# parallel. Each of those did two `grep "^$genome"` scans - one over the BED file
# (which has one line per aligned fragment, so millions of lines) and one over
# Ninja.genomes - then spawned bedtools, three awk processes and two bc
# processes. That is O(genomes) full scans of the BED plus ~6 process spawns per
# genome; the per-genome fork cost alone exceeded the arithmetic.
#
# bedtools genomecov already reports per-contig zero/non-zero depth runs for the
# entire reference in one invocation, so the whole loop collapses into a single
# sort + one genomecov + one awk aggregation. No GNU parallel dependency and no
# temporary file per genome.
################################################################################
coverage_table() {
    local bed_file=$1
    local out_file=$2
    local header=$3

    # genomecov needs the BED sorted in the same chromosome order as the genome
    # file, and -bga reports zero-coverage intervals too.
    # -k must cover all three columns: `sort -u` compares only the key fields,
    # so -k1,1 -k2,2n alone would discard intervals sharing chrom+start but
    # differing in end.
    LC_ALL=C sort -k1,1 -k2,2n -k3,3n -u ${SORT_OPTS} "${bed_file}" \
        > "${bed_file}.sorted"

    bedtools genomecov -i "${bed_file}.sorted" -g "${NINJA_GENOMES}" -bga \
        > "${bed_file}.bedg"

    awk -v OFS='\t' -v header="${header}" '
        NR == FNR { order[++n] = $1; want[$1] = 1; next }
        {
            genome = $1
            sub(/_Node.*/, "", genome)
            if (!(genome in want)) next
            span = $3 - $2
            if ($4 > 0) {
                nonzero[genome] += span
                total[genome]   += $4 * span
            } else {
                zero[genome] += span
            }
        }
        END {
            print header
            for (i = 1; i <= n; i++) {
                g = order[i]
                nz = nonzero[g] + 0
                span = nz + zero[g]
                pct   = (span > 0) ? (nz / span) * 100 : 0
                depth = (nz > 0)   ? total[g] / nz     : 0
                printf "%s\t%.4f\t%.4f\t%d\n", g, pct, depth, nz
            }
        }
    ' "${GENOME_LIST}" "${bed_file}.bedg" > "${out_file}"

    rm -f "${bed_file}.sorted" "${bed_file}.bedg"
}

# --- SINGULAR COVERAGE PROCESSING ---
echo "=== Compute Singular coverage and depth ==="
s="singular"
samtools sort -@ ${coreNum} -m ${sortMemMb}M -o ${SAMPLE_NAME}.singular_sorted.bam ${singular_bam}
samtools index -@ ${coreNum} ${SAMPLE_NAME}.singular_sorted.bam
bedtools bamtobed -i ${SAMPLE_NAME}.singular_sorted.bam | cut -f1,2,3 > ${SAMPLE_NAME}.${s}.bed

coverage_table "${SAMPLE_NAME}.${s}.bed" "${s}_summary_depth.tsv" \
    "$(printf 'Strain_Name\tSingular_Coverage\tSingular_Depth\tSingular_Bases')"

# Merge singular results
merge_abundance_coverage_table.py ${SAMPLE_NAME} ${in_abundance} ${s}_summary_depth.tsv

# --- ESCROW COVERAGE PROCESSING ---
echo "=== Compute Escrow coverage and depth ==="
s="escrow"
samtools sort -@ ${coreNum} -m ${sortMemMb}M -o ${SAMPLE_NAME}.escrow_sorted.bam ${escrow_bam}
samtools index -@ ${coreNum} ${SAMPLE_NAME}.escrow_sorted.bam
bedtools bamtobed -i ${SAMPLE_NAME}.escrow_sorted.bam | cut -f1,2,3 > ${SAMPLE_NAME}.${s}.bed

coverage_table "${SAMPLE_NAME}.${s}.bed" "${s}_summary_depth.tsv" \
    "$(printf 'Strain_Name\tEscrow_Coverage\tEscrow_Depth\tEscrow_Bases')"

# Merge escrow results with previous abundance data
merge_abundance_coverage_table.py ${SAMPLE_NAME} ${SAMPLE_NAME}.ninjaMap.abundance.csv ${s}_summary_depth.tsv

echo "=== Coverage Processing Complete ==="
echo "Results saved in: ${SAMPLE_NAME}.ninjaMap.abundance.csv"
