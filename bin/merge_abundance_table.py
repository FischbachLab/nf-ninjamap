#!/usr/bin/env python3
"""Attach per-genome coverage columns to the ninjaMap abundance table.

v3 paired the two files by row position (`zip(b_data, a_data)`), which is only
correct while both files list exactly the same genomes in exactly the same
order. Two things broke that:

  * The abundance table is sorted by Python's byte-order `sorted()`, while the
    coverage table came from shell `sort`, whose collation depends on the
    container locale. Under any non-C locale the two orders can diverge
    (underscores and case are weighted differently), silently shifting every
    coverage value onto the wrong strain.
  * coverage.sh dropped genomes that had no alignments entirely, so one absent
    genome shifted every row after it.

Matching on the strain name removes the dependency on both. A genome with no
coverage row is written with empty cells rather than shifting its neighbours.
"""

import csv
import sys

sample = sys.argv[1]
csv_file = sys.argv[2]   # <sample>.ninjaMap.abundance.csv
tsv_file = sys.argv[3]   # <sample>_summary_coverage.tsv
output_file = f"{sample}.ninjaMap.abundance.csv"

# Coverage table: first row is the header, the rest are keyed by strain name.
# Columns 1 and 2 are Percent_Coverage and Coverage_Depth.
with open(tsv_file, newline='') as f:
    rows = list(csv.reader(f, delimiter='\t'))

cov_header = rows[0][1:3] if rows else ['Percent_Coverage', 'Coverage_Depth']
cov_width = len(cov_header)
coverage = {row[0]: row[1:1 + cov_width] for row in rows[1:] if row}

merged = []
missing = []
with open(csv_file, newline='') as f:
    for i, row in enumerate(csv.reader(f)):
        if not row:
            continue
        if i == 0:
            merged.append(row + cov_header)
            continue
        values = coverage.get(row[0])
        if values is None:
            missing.append(row[0])
            values = [''] * cov_width
        # Pad short rows so every output line has the same column count.
        values = list(values) + [''] * (cov_width - len(values))
        merged.append(row + values)

with open(output_file, "w", newline='') as f:
    # csv.writer defaults to CRLF. Historical outputs use LF, and a stray \r
    # in a published text table is just noise.
    csv.writer(f, lineterminator='\n').writerows(merged)

if missing:
    print(f"WARNING: no coverage row for {len(missing)} strain(s), "
          f"e.g. {missing[:5]}", file=sys.stderr)

print(f"Merged file written to {output_file}")
