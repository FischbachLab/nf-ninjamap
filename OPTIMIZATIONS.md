# nf-ninjamap-2.0 — what changed from nf-ninjamap-1.0

`nf-ninjamap-1.0` is untouched. Everything below is in `nf-ninjamap-2.0`.

Changes are grouped by what they buy you. Each one names the v1 behaviour it
replaces so you can judge it, and the **Correctness fixes** section lists the
places where v1 was producing wrong numbers rather than just slow ones.

---

## 1. The big I/O win: stop re-staging the raw FASTQ

v1's alignment step took this input:

```groovy
bowtie2_alignment(db_ch.toSortedList(),
                  read_qc.out.qc_fastq_ch.join(seedfile_ch, by: 0))
```

That join pulled the **raw** R1 and R2 back out of the seedfile, so every
alignment task downloaded the untrimmed FASTQ from S3 a second time. Inside
`bowtie2.sh`:

* `raw2` was never read at all.
* `raw1` was used for exactly one thing: `totalReads=$(zcat raw1 | wc -l)/4`.

So each sample paid a full re-download of both raw FASTQ files (commonly tens of
GB) plus a full single-core decompression, to recover a number `read_qc` had
already computed one step earlier.

v2 has `read_qc` emit `Stats/read_counts.tsv` (two lines) and joins that instead.
Per sample this removes:

| | v1 | v2 |
|---|---|---|
| Raw FASTQ staged into alignment | R1 + R2 | none |
| Full decompressions of raw R1 | 2 (QC + align) | 1 (QC) |
| Full decompressions of trimmed FASTQ | 2 (align + contam) | 0 |

The post-trim count now comes from bbduk's own `Result:` line, with a
`zcat | wc -l` fallback if that line can't be parsed.

## 2. Thread counts now match the Batch reservation

`bowtie2.sh`, `contam.sh`, `coverage_parallel.sh` and `debug_parallel.sh` all
sized themselves with:

```bash
mycpu=$(grep -c ^processor /proc/cpuinfo)
```

Inside an AWS Batch container `/proc/cpuinfo` reports every core on the **host
instance**, not the vCPUs reserved for the job. When Batch packs several jobs
onto one large instance, each job sizes itself to the whole machine. A task
holding 8 vCPUs on a 64-core instance launched 64 concurrent workers; with
several such tasks co-resident the host is oversubscribed many times over and
every job on it slows down.

Meanwhile `params.coreNum = 8` was exported by the processes but ignored by
`bowtie2.sh`, and `bowtie2_alignment` requested `cpus 16`. So the declared
reservation, the parameter and the actual thread count were three different
numbers.

v2 takes all thread counts from `task.cpus`. `--coreNum` is accepted but warns
that it is ignored; resize a step with its `withLabel:` block instead.

Related: `ninjaMap_parallel.py` has a `-threads` option for BAM
(de)compression that v1 never passed, so the core abundance step decoded a
multi-GB BAM on one core while holding 8 reserved vCPUs. v2 passes it.

## 3. Resume was disabled

```groovy
process {
  cleanup = true
  cache = false
}
```

`cache = false` disables Nextflow's resume for every process: a restart after
any failure recomputed every sample from scratch. `cleanup = true` is not a
process directive at all (it is a top-level option) and was silently ignored.

v2 uses `cache = 'lenient'`, which hashes on size and timestamp rather than full
content — the right choice when the work directory is on S3 — so `-resume`
works.

## 4. ONEZONE_IA on the work directory costs more, not less

`aws.client.uploadStorageClass = 'ONEZONE_IA'` applied to intermediate task
files. ONEZONE_IA bills a **30-day minimum duration per object** plus a per-GB
retrieval charge. Work-directory BAMs live for hours, so every one of them was
billed as if it lived a month, and read back at a retrieval charge. Changed to
`STANDARD`.

## 5. Retry only what a retry can fix

v1 set a sensible exit-code filter at the `process` scope and then overrode it
in every single process with a blanket `errorStrategy 'retry'`. A deterministic
failure — malformed input, a script bug — was retried 2–3 times at full cost
before failing anyway.

v2 keeps one policy: retry on `104, 134, 137, 139, 143, 255` (S3 connection
reset, OOM-kill, Spot reclaim) and `finish` otherwise.

> If you would rather one bad sample not stop the run, change `finish` to
> `ignore` — but note that silently drops that sample from the aggregate.

## 6. Work done once per run instead of once per sample

`samtools faidx` over the whole multi-FASTA, plus the `cut | sed | sort -u` that
builds `DBGenomeNameList.txt`, ran inside `ninjaMap_coverage_general`,
`coverage_parallel.sh` and `debug_parallel.sh` — separately for every sample.

v2 adds a `prepare_reference` process that builds `Ninja.genomes` and
`DBGenomeNameList.txt` once and broadcasts them. It uses `storeDir`, so the
tables are also reused across runs against the same database. The scripts still
build them locally if invoked standalone.

## 7. Streaming instead of intermediate files

**`bowtie2.sh`** wrote an unsorted BAM to disk and read it back:

```bash
bowtie2 ... | samtools view -bh -o tmp/$S.bam -        # write
samtools sort -n tmp/$S.bam | samtools fixmate - - | samtools sort -o final.bam   # read
```

v2 pipes bowtie2 straight into the sort/fixmate/sort chain, removing one full
write and read of the largest file in the pipeline. `samtools sort -m` is now
set from `task.memory` so the two piped sorts cannot add up to an OOM kill.

It also copied the staged bowtie2 index with `cp -r` — a second multi-GB copy of
a directory Nextflow had already placed in the task dir. v2 symlinks it.

**`contam.sh`** wrote an uncompressed SAM, converted it to BAM, then ran
flagstat over that:

```bash
bowtie2 ... -S Human_mapped_and_unmapped.sam
samtools view -bS Human_mapped_and_unmapped.sam > ...bam
samtools flagstat ...bam > stats.txt
```

For a deeply sequenced sample that SAM alone can be hundreds of GB of task
disk. Neither file is a declared output — only flagstat's numbers are used — so
v2 pipes bowtie2 directly into `samtools flagstat`. Nothing but the stats file
is written. This runs twice (human and mouse), so it is two such files avoided
per sample.

## 8. `coverage.sh`: O(genomes x contigs) to O(contigs)

```bash
for i in $(cat DBGenomeNameList.txt); do
    grep $i ${SAMPLE}_coverage.txt | awk '{c+=$6; s+=$2*$3; l+=$3} END {...}'
done
```

The whole coverage table was rescanned once per genome. ~120 passes for hCom2;
for a database with thousands of genomes it dominates the step. v2 does one
hash-grouped awk pass. (It also fixes two wrong-number bugs — see below.)

## 9. `coverage_parallel.sh`: drop the per-genome fan-out entirely

v1 ran one `calculate_coverage_for_genome` process per genome under GNU
`parallel`. Each invocation did two `grep "^$genome"` scans — one over the BED
file, which has a line per aligned fragment — then spawned `bedtools` plus three
`awk` and two `bc` processes, writing three temp files. That is O(genomes) full
BED scans plus ~6 process spawns per genome; for small genomes the fork cost
alone exceeded the arithmetic.

`bedtools genomecov` already reports per-contig depth runs for the whole
reference in one invocation, so v2 collapses the loop to one sort + one
`genomecov` + one awk aggregation. No GNU `parallel` dependency, no temp file
per genome. Verified to produce identical numbers to the v1 per-genome math.

## 10. `bamParser.py` per-alignment hot path

This runs once per alignment record, and the pipeline aligns with `-k 200`.

* `dict(aln.tags)["NM"]` decoded and materialised **every** auxiliary tag into a
  new dict per record, to read one of them. Now `aln.get_tag("NM")`.
* `aln.infer_read_length()` was called twice per record. Now once.
* The read filter was a `defaultdict(int)` probed with `reads[aln.query_name]`,
  which **inserts** a key on every miss — so the filter grew to hold every query
  name in the BAM. Now a `set`.
* Added `-threads` for BGZF (de)compression; `coverage.sh` passes `task.cpus`.
* Guarded the final percentage against an empty BAM (`ZeroDivisionError`).

## 11. bbduk heap followed the retry

`read_qc` requested `memory { 16.GB * task.attempt }` but `read_qc.sh` hardcoded
`bbduk.sh -Xmx12g`. A retry at 32 GB still ran the JVM at 12 GB and hit the same
OOM. v2 derives the heap from `task.memory` (85%, floor 4 GB). The same applies
to the `reformat.sh` calls, which had no `-Xmx` at all.

`read_qc.sh` also used `pigz` for decompression where the image provides it
(falling back to `gzip`), deduplicated the two passes over the header sample
into one awk, and compresses the dedup output inline instead of writing an
uncompressed FASTQ and re-reading it through `reformat.sh`.

## 12. Optional second pass over votes.csv.gz

`ninjaMap_parallel.py` finishes with `check_votes()`, which re-reads and
re-parses the whole (multi-GB) gzipped votes file through `csv.DictReader` to
re-verify per-read vote sums. `assign_votes()` already asserts that invariant
inline as it writes ("Voter fraud detected"). The audit is a belt-and-braces
check on top.

It is **still on by default** — correctness behaviour is unchanged unless you
opt out — but `--ninja_audit false` now skips it via a new `-no-audit` flag.

---

## Correctness fixes

These are real defects in v1's code. Their **real-world exposure is narrower
than the code alone suggests**, and the measured scope is stated per defect
below. Read that before assuming past results are wrong.

Summary of exposure, measured against the actual databases and a production
output (see `validation/`):

| Defect | Status in v1 | Measured exposure |
|---|---|---|
| (a) substring genome matching | real | **1 of 60** databases has colliding genome names (`hCom2_plus_19_small_intestine_strains`, 2 genomes). The other 59, HCom2 and 5strains included, are clean. |
| (b) dropped rows cascade | real in `coverage.sh` | Did **not** fire in the production HCom2 run checked: 120 rows for 120 genomes. Needs a genome absent from the pileup output, i.e. a genome-list / reference-FASTA mismatch. |
| (c) locale-dependent merge order | real | Latent. Requires the container locale to collate differently from byte order; no evidence it has fired. |
| (e) empty alignment log | real | Fired on every run. Cosmetic. |
| (f) unreachable contam flags | real | Fired on every run: the documented force behaviour was simply unavailable. |
| (g) division by zero on empty sample | real | Fires only on a sample with zero post-trim reads. |
| (h) multi-line `grep "mapped ("` | real | Fires on samtools >= 1.13, which adds a `primary mapped (` line. |

So (a) and (b) are worth fixing and worth knowing about, but on current
databases and well-formed inputs v1's numbers were, as far as can be measured,
not being corrupted by them. The honest framing is *latent defects closed*, not
*wrong results corrected* - with the exception of
`hCom2_plus_19_small_intestine_strains`, where (a) did inflate two genomes.

### a. Substring genome matching corrupted coverage

`coverage.sh` used `grep $i coverage_file` — an unanchored substring match. Any
genome whose name is a substring of another genome's name absorbed that
genome's contigs. Demonstrated on synthetic input where `GenomeAB` exists
alongside `GenomeA`:

```
v1:  GenomeA  61.6129  16.1613     <- includes GenomeAB's contigs
v2:  GenomeA  63.3333  16.6667     <- GenomeA only
```

v2 groups on the contig name with the `_Node...` suffix stripped, which is an
exact match. `coverage_parallel.sh` had the same `grep "^$genome"` issue.

**Measured exposure.** `validation/scan_db_name_collisions.sh` checked all 60
databases under `s3://maf-versioned/ninjamap/Index`. Exactly one has genome
names where this bites:

```
hCom2_plus_19_small_intestine_strains   139 genomes   2 collisions
  Bifidobacterium-catenulatum-DSM-16992  inside  Bifidobacterium-catenulatum-DSM-16992-MAF-2
  Subdoligranulum-sp-4-3-54A2FAA         inside  Subdoligranulum-sp-4-3-54A2FAA-MAF-2
```

For that database, those two genomes' coverage and depth were inflated by
absorbing their `-MAF-2` counterparts. HCom2, HCom1, 5strains, all MITI and SC
databases are clean, so their results are unaffected by this defect. The
`<name>` / `<name>-MAF-N` pattern is the thing to watch when adding strains.

### b. Genomes with no alignments were dropped, shifting every later row

For a genome present in `DBGenomeNameList.txt` but absent from the pileup
output, v1's awk divided by zero (`l` was 0), printed `awk: division by zero` to
stderr and emitted **no row**. Because `merge_abundance_table.py` paired
abundance and coverage **by row position**, one missing row shifted every
subsequent genome's coverage onto the wrong strain, and silently truncated the
last genome off the table:

```
abundance:  GenomeA 50.0 | GenomeB 30.0 | GenomeC 20.0
coverage:   GenomeA 90,10            | GenomeC 0,0      (GenomeB had no alignments)

v1 merge:   GenomeA,50.0,90,10
            GenomeB,30.0,0,0     <- GenomeC's coverage, on GenomeB
                                 <- GenomeC missing entirely

v2 merge:   GenomeA,50.0,90,10
            GenomeB,30.0,,       <- blank + warning on stderr
            GenomeC,20.0,0,0
```

Two independent fixes: every genome in the list now gets a row (zero-filled),
**and** the merge matches on strain name instead of position.

**Measured exposure.** This did not fire in the production HCom2 run checked
(`Results/Ninjamap/HCom2/v2/20231213_TY-mNGS/1031_Group_2_B_Frozen`): the table
has 120 rows for 120 genomes. The reason is that `pileup.sh` reports every
reference contig, including zero-coverage ones, so every genome in the list has
matching rows and the denominator is never zero. Triggering it needs a genome
present in the binmap-derived list but absent from the reference FASTA.

It is also specific to `coverage.sh`. The `--coverage` path in
`coverage_parallel.sh` does **not** drop rows: it greps the genome file (which
has all contigs) and `bedtools genomecov` over an empty BED still emits
zero-depth intervals, so a genome with no alignments still gets a row.
`validation/t1_coverage_parallel.sh` confirms v1 emitting `GenomeZero  0 0 0`.

### c. Positional merge depended on shell locale

Even with no missing rows, the positional merge assumed the abundance table
(sorted by Python's byte-order `sorted()`) and the coverage table (sorted by
shell `sort`) agreed. Under any non-C locale `sort` weights underscores and case
differently from byte order, so the two could diverge and shift coverage onto
the wrong strains. v2 matches by name, and additionally pins the genome-list
sort to `LC_ALL=C`.

On well-formed input v1 and v2 produce byte-identical merges — verified.

### d. `sort -u` with partial keys

In the new `coverage_parallel.sh` the BED dedup is keyed `-k1,1 -k2,2n -k3,3n`.
`sort -u` compares **only the key fields**, so `-k1,1 -k2,2n` alone would have
discarded intervals sharing chrom+start but differing in end. Called out
because it is an easy thing to reintroduce.

### e. The alignment log was always empty

```bash
bowtie2 ... | samtools view -bh -o ${TMP}/$S.bam - | tee -a Logs/read_mapping.log.txt
```

`-o` sends the BAM to the file, so nothing reached the pipe and the log entry
was always empty. v2 captures bowtie2's stderr summary, which is what was
wanted.

### f. Host contamination flags were unreachable

`params.check_human` and `params.check_mouse` are documented as "force to check
regardless of the alignment rate", but the script never saw them. They only
appeared in `when: params.check_human && params.check_mouse`, which gated the
whole process and required **both** to be true to run **either** check. Inside,
both checks were hard-gated on `alignmentRate < thres`.

v2: `when:` uses `||`, each host is independently gated on its own flag, and the
documented force behaviour is a real option, `--force_contam_check`. The
`alignmentRate` comparison is evaluated once instead of twice.

### g. Division by zero on an empty sample

`alignmentRate=$(( uniqueReads * 100 / readsAfterTrim ))` crashed the task when
`readsAfterTrim` was 0. Now guarded.

### h2. Boolean params were truthy as strings (found by the Batch run)

`--plot false` on the command line arrives as the **string** `"false"`, which
Groovy treats as true, so `when: params.plot` ran the aggregation anyway. The
same applied to `check_human`, `check_mouse`, `force_contam_check`,
`ninja_audit` and `publish_unmapped`.

v2 compares the rendered string instead (`"${params.plot}" != 'false'`) and
normalizes the values it exports to the shell, which works for both a real
boolean and a string on every Nextflow version. v1 had the same latent issue on
`params.plot`, `check_human` and `check_mouse`.

### h3. `aws.client.maxErrorRetry = 100` aborts the run on Nextflow 26

Inherited from v1. Nextflow 26's AWS CRT S3 client validates the retry strategy
and rejects any value above 63 (the exponential backoff overflows 2^64), killing
the run after 1.8 s, before a single task is submitted:

```
Could not create retry strategy with standard-retry-options
(aws_last_error: AWS_ERROR_INVALID_ARGUMENT(34))
```

Measured: 63 works, 64 fails. Set to 10, which is already generous for S3.
`aws.client.protocol` was also dropped in recent Nextflow ("Unrecognized config
option") and is now commented out; HTTPS is the default.

### h4. Merge wrote CRLF

`csv.writer` defaults to a CRLF line terminator, so both v1 and v2 emitted CRLF
in the published abundance table while the historical outputs use LF. Now pinned
to LF, which makes v2's table byte-identical to the stored reference.

### h. `grep "mapped ("` matched more than one line

`samtools flagstat` output contains both `mapped (` and `primary mapped (`, so
the `cut` pipelines could pick up a second value. Pinned with `head -1`.

---

## Nextflow compatibility

v1 does not compile on Nextflow 24.10+ (strict syntax). v2 does, and the changes
are valid on older DSL2 releases too:

* `import groovy.json.JsonOutput` → fully-qualified `groovy.json.JsonOutput.toJson`.
* Top-level statements (help check, validation, channel construction) moved into
  a named `NINJAMAP` workflow; the entry workflow is an `if/else` on `--help`.
  Avoids both `return` (not allowed in a workflow body) and `exit()` (whose
  availability is version-dependent).
* `workflow.onComplete` moved to `nextflow.config`. A top-level block is a
  statement, and registering it from inside the workflow body leaves `workflow`
  unresolvable inside the closure.
* `errorStrategy = 'ignore'` → `errorStrategy 'ignore'` (directives take no `=`).
* `aggregate_ninjaMap` had `when:` before `input:`; required order is
  directives, `input:`, `output:`, `when:`, `script:`.
* `publishDir "...${sample}..."` → `publishDir path: { "...${sample}..." }`.
  The v2 parser evaluates a directive's GString eagerly at process-definition
  time, so interpolating an input variable failed with `No such variable`.

The `docker` profile now also sets `process.executor = 'local'`, so
`-profile docker` no longer requires the `nf-amazon` plugin.

---

## Resource configuration

Per-process `cpus`/`memory` blocks were replaced with six `withLabel:` classes
in `nextflow.config` (`tiny`, `small`, `qc`, `align`, `ninja`, `coverage`), so
resizing a step is one edit. Reservations match v1 except that `small` gets 4
cpus instead of 2.

Every class now also sets `time`, which v1 omitted entirely — a hung task had no
timeout and ran until Batch's own limit.

A `trace` block is included (disabled by default). Enable it and size the labels
from real `%cpu` and `peak_rss` numbers rather than guessing:

```
-with-trace
```

---

## What was NOT changed

* The ninjaMap voting algorithm, its BED masking policy and the
  minimum-singular-vote denominator are untouched.
* `coverage_debug.sh` and `ninjaMap_coverage_debug` are still the legacy
  sequential path; the calling process stays commented out in `main.nf` as in
  v1. Only the CPU detection and `samtools sort` invocation were corrected.
* The R aggregation (`aggregate_ninjamap_results.R`) is unchanged.
* Container images are unchanged — v2 assumes the same images. `pigz` and GNU
  `parallel` are both optional, with fallbacks.

## Verification status

### End-to-end on AWS Batch: PASSED

One real sample (`syn_5strains`, 606,781 fragments) against the 5strains
database, compared with the stored production result at
`Results/Ninjamap/5strains/20230814`:

```
read_accounting    v2: 606781, 606781, 543816
                  ref: 606781, 606781, 543816     <- identical

abundance table   identical to the reference for all 5 strains, to full
                  printed precision (same md5 once line endings are normalized)
```

9/9 tasks, 8m51s. `prepare_reference` was served from `storeDir` on the second
run, confirming the cross-run reuse works.

The first attempt used the production default `--minQuality 30` and produced a
table that differed on coverage and depth. That turned out **not** to be a
regression: these synthetic reads have quality scores clustered at Q26-Q34,
right at the `trimq=30` threshold, so bbduk's quality trim cuts them below
`minlen=50` and discards 84% of reads. v1 passes bbduk identical trimming flags
and would discard exactly the same reads; the 2023 reference was evidently
produced with a lower `--minQuality`. Re-running at `--minQuality 20` reproduced
the reference exactly. Worth knowing when comparing against old results.

That first attempt also surfaced defects h2 and h3 above, both inherited from v1.

### Host contamination: confirmed on Batch (2026-11-25, run `ab_v2_20261125-150519`)

The first pass through this run exposed a defect and then a defect in its own
fix. Both are closed, and the result now matches the reference exactly:

```
v2:   syn_5strains,Human,0,0.00,0,0.00      ref:  syn_5strains,Human,0,0.00,0,0.00
      syn_5strains,Mouse,0,0.00,0,0.00            syn_5strains,Mouse,0,0.00,0,0.00
```

**1. EFS was not mounted into the task container.** `ninjaMap_contam` finished
in **278 ms** at 0 peak RSS and published a row of blank fields where the
reference has zeros. EFS *is* mounted on the compute hosts at `/mnt/efs` (SSM
`/gwfcore/maf-pipelines/efs-shared-file-system` -> `fs-affa1da9`, via the launch
template), but Nextflow generates its own task job definitions and those carry
no `mountPoints`, so `params.ref_db_path` simply did not exist inside the
container. Fixed by `aws.batch.volumes = ['/mnt/efs:/mnt/efs:ro']` in
`conf/aws_batch.config`. Confirmed directly: a throwaway one-process pipeline
using the same config listed `/mnt/efs/databases/Bowtie2/{human,mouse}` from
inside the container.

Note that **v1 has no `volumes` setting either**, so v1 run through this queue
has the same silent failure. It is a configuration gap, not a v1-vs-v2
difference.

**2. The guard added in (1) rejected the mouse index.** `contam.sh` was
hardened to refuse to publish blanks, checking for the index with
`compgen -G "<prefix>*.bt2"`. bowtie2 writes a **large** index as `.bt2l`, and
resolves either form transparently from the same `-x` prefix. On this share the
human index is `.bt2` and the mouse index is `.bt2l`, so the guard passed human
and failed mouse - loudly, with the intended diagnostic, which is how it was
found. The glob now accepts both.

Resumed run: `completed=2 cached=7`, `prepare_reference` served from `storeDir`.
`ninjaMap_contam` went from 278 ms / 0 RSS to **24.5 s, 563% cpu, 3.7 GB peak
RSS, 8.3 GB read** - real work against both indexes. Abundance and read
accounting re-verified against the reference in the same run: identical.

The underlying reporting defect is worth stating plainly, because v1 shares it:
both versions captured the flagstat numbers with `grep | cut` inside a command
substitution and appended them unchecked, so an unreachable index yielded empty
strings, **exit 0**, and a published row that reads like a measurement of zero
contamination. `contam.sh` now checks three things and exits non-zero on each:
the index exists (either format), flagstat produced output, and the parse
returned values.

One thing deliberately left as in v1: only `Logs/Host_Contaminants_stats.csv`
is a declared output, so the per-host bowtie2 logs and flagstat files stay in
the task's work directory and are never published. v1 declares exactly the same
single output.

### Tier 1 local tests: PASSED

`validation/run_tier1.sh` - three differential tests against independent
oracles, no containers required. See `validation/README.md`.

### Still not exercised

* the `--coverage 1` and `--debug 1` paths (compile and `-preview` only), which
  means `coverage_parallel.sh` has not run end to end on real data, only against
  the Tier 1 oracle;
* `ninjaMap_coverage_debug` / `debug_parallel.sh` (legacy, still unwired);
* `aggregate_ninjaMap`: it ran during the first attempt and failed inside
  `aggregate_ninjamap_results.R` with "Discrete value supplied to continuous
  scale" on a single-sample project. That R script is unmodified from v1, so
  this looks pre-existing for one-sample runs, but it was not confirmed against
  v1 directly;
* multi-sample behaviour - only one sample has been run;
* the genome masking (`--mask`) path.

---

## Known fragility, deliberately left alone

`bowtie2.sh` and `contam.sh` both read the aligned-fragment count as:

```bash
samtools flagstat $bam | awk 'NR == 7 {print $1}'
```

Line 7 is the `mapped (` row only on samtools >= 1.13, which added the `primary`
and `primary duplicates` rows. On an older samtools line 7 is `read1`, and the
number reported would be wrong.

This was **not** changed, because changing it would alter a reported statistic
relative to v1 on the current container. The end-to-end run confirms the current
image reports the expected value (`Fragments_Aligned` matched the reference
exactly), so it is correct as things stand. If you ever bump the samtools
version in `docker_files/`, replace both with a pattern match:

```bash
samtools flagstat -@ ${coreNum} "$bam" | grep -m1 ' mapped (' | cut -d' ' -f1
```
