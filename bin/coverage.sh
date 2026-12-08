#!/bin/bash -x
# shellcheck disable=SC2086
# shellcheck disable=SC2154

#set -e
set -u
set -o pipefail

SAMPLE_NAME=$1
bam=$2
bai=$3
REF=$4
# Built once per run by prepare_reference instead of per sample. v3 re-ran
# `samtools faidx` over the whole multi-FASTA in every one of these tasks.
NINJA_GENOMES=${5:-Ninja.genomes}
GENOME_LIST=${6:-DBGenomeNameList.txt}

coreNum="${coreNum:-8}"

bamParser.py -bam $bam -id 100 -aln_len 100 -out "${SAMPLE_NAME}.filtered.bam" -threads ${coreNum}

pileup.sh in=${SAMPLE_NAME}.filtered.bam out=${SAMPLE_NAME}_coverage.txt overwrite=t delcoverage=f 2>${SAMPLE_NAME}_stats.txt

# Aggregate per-contig pileup rows up to per-genome totals in a single pass.
#
# v3 looped over every genome and ran `grep <genome> <coverage file>`, so the
# whole coverage table was rescanned once per genome - O(genomes x contigs).
# For hCom2 that is ~120 passes; for a database with thousands of genomes it
# dominates the step. One hash-grouped pass is O(contigs).
#
# Two further fixes carried in the same rewrite:
#   * v3's `grep $i` was an unanchored substring match, so a genome whose name
#     is a substring of another genome's name absorbed that genome's contigs.
#     Grouping on the contig name with the _Node suffix stripped is exact.
#   * A genome present in the list but absent from the pileup output made v3's
#     awk divide by zero and emit no row at all. Since the downstream merge
#     pairs abundance and coverage rows by position, one missing row shifted
#     every subsequent genome's coverage onto the wrong strain. Every genome in
#     the list now gets a row, zero-filled when it has no alignments.
#
# Columns (pileup.sh covstats): 1=ID 2=Avg_fold 3=Length ... 6=Covered_bases
awk -v OFS='\t' '
    NR == FNR { order[++n] = $1; want[$1] = 1; next }
    FNR == 1 && /^#/ { next }
    {
        genome = $1
        sub(/_Node.*/, "", genome)
        if (!(genome in want)) next
        covered[genome] += $6
        bases[genome]   += $2 * $3
        length_bp[genome] += $3
    }
    END {
        print "Stain_Name", "Percent_Coverage", "Coverage_Depth"
        for (i = 1; i <= n; i++) {
            g = order[i]
            if (length_bp[g] > 0)
                print g, covered[g] / length_bp[g] * 100, bases[g] / length_bp[g]
            else
                print g, 0, 0
        }
    }
' "${GENOME_LIST}" "${SAMPLE_NAME}_coverage.txt" > ${SAMPLE_NAME}_summary_coverage.tsv

# The filtered BAM is only an input to pileup.sh and is not a declared output.
rm -f "${SAMPLE_NAME}.filtered.bam"
