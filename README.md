# ninjaMap

## **Accurate strain-level abundance profiling for defined microbial communities.**

## *ninjaMap pipeline 2.0 — a complete restructure of the original ninjaMap workflow.*

ninjaMap aligns short reads against a defined-community reference, then assigns
each read pair to a strain by a voting scheme: a pair that maps uniquely to one
genome is *singular*, a pair that maps equally well to several is held in
*escrow* and distributed in proportion to the singular evidence. The result is a
per-strain read fraction, coverage and depth.

→ **[Workflow diagram](workflow.md)** · **[What changed in this revision](OPTIMIZATIONS.md)** <!--· **[Validation](validation/README.md)** -->

---

## About this revision

The pipeline version is **2.0**, which is a performance and correctness revision of 1.0. The
science is unchanged — the voting algorithm, the database format and the output
schema are all the same, and it reproduces `nf-ninjamap`'s published abundance
tables exactly on the verification sample.

* Speed: the 2.0 version of ninjaMap voting algorithm is 1.7–2.1× faster on the tested dataset and at every CPU count.
* Memory: the 2.0 version of ninjaMap voting algorithm uses 3.6–3.8× less peak memory, a saving of 73–74%.

<!--
What changed is how much the pipeline costs to run, plus a handful of places
where `nf-ninjamap` was quietly producing wrong numbers. The short version:

| | |
|---|---|
| **Raw FASTQ no longer re-staged** | `nf-ninjamap` downloaded and decompressed the untrimmed reads a second time in the alignment step, to recover a read count it had already computed |
| **Threads match the reservation** | Scripts sized themselves from `/proc/cpuinfo`, which inside an AWS Batch container reports the whole host — an 8-vCPU task could launch 64 workers |
| **`-resume` works** | `nf-ninjamap` set `cache = false`, forcing a full recompute of every sample on every restart |
| **Retries are selective** | Only exit codes a retry can actually fix (OOM-kill, Spot reclaim, S3 reset). A deterministic failure now fails once instead of three times |
| **Shared work done once** | Reference indexing and the contig→genome tables are built per run, not per sample |
| **Correctness fixes** | Latent defects closed. See the Correctness fixes section of [OPTIMIZATIONS.md](OPTIMIZATIONS.md) |

**Run with the defaults and nothing changes.** On the default settings this
revision reproduces version 2.0's results — the verification sample's abundance
table is identical to the stored production result to full printed precision.
The changes above are about cost and robustness, not about different numbers.

The correctness fixes close defects that were real in the code but, as measured
against all 60 production databases, were not firing on well-formed input. The
one exception is `hCom2_plus_19_small_intestine_strains`, where two genome names
are substrings of two others and their coverage and depth were inflated; that
database's results do change. HCom2, HCom1, 5strains and all MITI and SC
databases are unaffected. [OPTIMIZATIONS.md](OPTIMIZATIONS.md) gives the
measured exposure of each defect.

`nf-ninjamap` is untouched and remains the reference implementation.

---
-->
## Inputs

### Seedfile

A CSV **with a header row**, three columns:

```csv
sampleName,R1,R2
sample01,s3://my-bucket/reads/sample01_R1.fastq.gz,s3://my-bucket/reads/sample01_R2.fastq.gz
sample02,s3://my-bucket/reads/sample02_R1.fastq.gz,s3://my-bucket/reads/sample02_R2.fastq.gz
#sample03,s3://my-bucket/reads/sample03_R1.fastq.gz,s3://my-bucket/reads/sample03_R2.fastq.gz
```

The header text itself is ignored — columns are read by position, so they must
be in the order sample name, R1, R2. A row whose sample name begins with `#` is
skipped, which is a convenient way to park samples without deleting the line.

R1 and R2 must be **absolute paths or URIs** — a relative path is rejected with
`Not a valid path value`, whatever directory you launch from.

### Database

The default is `HCom2_20221117` under `s3://maf-versioned/ninjamap/Index`, laid
out as `<db_path>/<db>/db/` containing `bowtie2_index/`, the reference `.fna`
and a `.ninjaIndex.binmap.csv`.

External users can point `--db_path` at the published hCom2 index instead:

```
https://zenodo.org/record/7872423/files/hCom2_20221117.ninjaIndex.tar.gz
```

---

## Running it

### AWS Batch — the usual case

```bash
aws batch submit-job \
    --job-name nf-ninjamap \
    --job-queue priority-maf-pipelines \
    --job-definition nextflow-production \
    --container-overrides command="FischbachLab/nf-ninjamap \
"--seedfile", "s3://genomics-workflow-core/Results/Ninjamap/project/example.seedfile.csv", \
"--project", "my_project", \
"--db", "HCom2_20221117", \
"--db_prefix", "HCom2", \
"--db_path", "s3://maf-versioned/ninjamap/Index", \
"--output_path", "s3://genomics-workflow-core/Results/Ninjamap" "
```

Add `"-resume"` as the first argument to pick up a previous run instead of
recomputing it. 

> **Careful with commas.** The `--container-overrides command="…"` form above is
> AWS CLI *shorthand*, which splits the value on **every comma** before the
> container ever starts. A parameter whose value is itself comma-separated is
> torn into separate tokens, Nextflow keeps only the first and silently ignores
> the rest — the job succeeds with a partial result and no error. If you need a
> comma inside a value, submit JSON instead:
> `--container-overrides '{"command":["FischbachLab/nf-ninjamap","--db","a,b"]}'`

### AWS Batch — parameters from a file

Every parameter can come from a JSON file instead of the command line.
[`assets/example_parameters.json`](assets/example_parameters.json) is a
ready-to-edit starting point. Upload your copy to S3 and point `-params-file`
at it.

Every value in it matches the default in `nextflow.config`, so it is a safe
starting point: change what you need, and delete any line to fall back to the
default.

A copy of the parameters actually used is written to
`<output_path>/<db>/<project>/pipeline_info/parameters.json` on every run, so a
finished run documents its own inputs and can be resubmitted verbatim.

```bash
aws batch submit-job \
    --job-name nf-ninjamap-MITI \
    --job-queue priority-maf-pipelines \
    --job-definition nextflow-production \
    --container-overrides command="FischbachLab/nf-ninjamap, \
"-params-file", "s3://genomics-workflow-core/Results/Ninjamap/parameters/example_parameters.json" "
```

### Locally or on a lab server

```bash
nextflow run main.nf \
    --seedfile /path/to/seedfile.csv \
    --output_path /absolute/path/to/output \
    -profile docker
```

```bash
nextflow run main.nf --help
```

### Test dataset

A small paired-end dataset lives in [`data/`](data) — 702 read pairs, about
127 KB — enough to exercise the plumbing end to end without waiting on a real
sample.

Build a seedfile for it and run:

```bash
printf 'sampleName,R1,R2\ntest_sample,%s/data/read1.fastq.gz,%s/data/read2.fastq.gz\n' "$PWD" "$PWD" > test_seedfile.csv
```

```bash
nextflow run main.nf --seedfile test_seedfile.csv --db 5strains --db_prefix 5strains --output_path /path/to/test_out -profile docker
```

The seedfile is generated rather than committed because **R1 and R2 must be
absolute paths or URIs**. Nextflow rejects a relative path in a seedfile column
with `Not a valid path value: 'data/read1.fastq.gz'`, whatever directory you
launch from — the paths are consumed as process inputs, not resolved against
the launch directory.
<!-->
This still needs a database and the containers. `5strains` (~50 MB) is the
cheapest one to pull; `validation/run_v4_batch.sh` uses it for the same reason.
With 702 pairs against a full community most strains will come back at zero,
which is expected — the point is that every process runs and the output tree is
written, not that the abundances mean anything.
-->

---

## Parameters

### Required

| Parameter | Description |
|---|---|
| `--seedfile` | CSV of sample name, R1, R2 |
| `--db` | Database name, e.g. `HCom2_20221117` |
| `--db_prefix` | Database prefix, e.g. `HCom2` |
| `--db_path` | Database location (S3 prefix or URL) |
| `--output_path` | Output location |

### Common options

| Parameter | Default | Description |
|---|---|---|
| `--project` | `TEST` | Project name; becomes a folder in the output path |
| `--sampleRate` | `1` | Downsampling rate, 0–1 |
| `--minQuality` | `30` | Trim regions whose average quality falls below this |
| `--minLength` | `50` | Discard reads shorter than this after trimming |
| `--coverage` | `1` | Emit singular and escrow coverage and depth. Set to `0` to skip that step |
| `--debug` | `0` | Set to `1` to emit per-strain BAMs. Requires `--coverage 1`, which is now the default |
| `--mask` | — | S3 path to a BED file for genome masking |
| `--plot` | `true` | Generate the aggregate plots |
| `--auto_sampling` | `true` | Downsample automatically above the processing limit |
| `--check_human` / `--check_mouse` | `true` | Screen for host contamination |
| `--alignmentThres` | `95` | Run the host check only below this alignment rate |
| `--force_contam_check` | `false` | Run the host check regardless of alignment rate |

### New in this revision

| Parameter | Default | Description |
|---|---|---|
| `--ninja_audit` | `true` | Independent disk-backed voter audit. It re-reads the whole multi-GB `votes.csv.gz` a second time; the per-read invariant is already asserted inline, so set `false` to skip it on trusted runs |
| `--publish_unmapped` | `true` | Publish non-concordant read pairs. Large, and no downstream process consumes them |
| `--coreNum` | — | **Deprecated and ignored.** Thread counts now follow `task.cpus`. Passing it logs a warning; resize a step via its `withLabel:` block in [`nextflow.config`](nextflow.config) |

### Resources

Every process carries a resource label, and all six are defined in one block in
[`nextflow.config`](nextflow.config). Memory and wall time scale with
`task.attempt`, so a retry after an OOM-kill gets more room.

| Label | CPUs | Memory | Time | Used by |
|---|---:|---:|---:|---|
| `tiny` | 2 | 4 GB | 1 h | table merges, completion marker |
| `small` | 4 | 8 GB | 4 h | reference prep, aggregation |
| `qc` | 8 | 16 GB | 8 h | read QC |
| `align` | 16 | 32 GB | 24 h | bowtie2, host contamination |
| `ninja` | 8 | 32 GB | 24 h | abundance calling |
| `coverage` | 8 | 16 GB | 12 h | coverage and depth |

Enable the `trace` block in `nextflow.config` to get real CPU, memory and I/O
per task, which is how to size these for your own data rather than guessing.

---

## Output

Results are written to:

```
<output_path>/<db>/<project>/
```

Note that this is keyed on `--db`, the full database name, not `--db_prefix`.
For example:

```
s3://genomics-workflow-core/Results/Ninjamap/HCom2_20221117/my_project/
```

### Per project

| Path | Contents |
|---|---|
| `pipeline_info/` | `parameters.json` and `software_versions_ninjamap.txt` |
| `aggregated_ninjamap_results/` | Abundance tables and plots merged across all samples |

### Per sample

Each sample gets its own folder containing four subfolders.

**`bowtie2/`** — reads aligned to the defined-community database, as a
coordinate-sorted BAM plus its index. With `--publish_unmapped true`, the
non-concordant pairs are here too.

**`Logs/`** — per-step logs: `bbduk.log.txt`, `read_mapping.log.txt` and
`Host_Contaminants_stats.csv`.

**`Stats/`**

- `adapter_trimming_stats_per_ref.txt` — adapter trimming statistics
- `read_accounting.csv`

  | Column | Meaning |
  |---|---|
  | `Sample_Name` | Sample name |
  | `Total_Fragments` | Total input raw read pairs |
  | `Fragments_After_Trim` | Read pairs surviving QC |
  | `Fragments_Aligned` | Aligned read pairs |

**`ninjaMap/`** — the results proper.

1. **`*.ninjaMap.abundance.csv`** — abundance, coverage and depth per strain

   | Column | Meaning |
   |---|---|
   | `Strain_Name` | Strain name |
   | `Read_Fraction` | Abundance in the community, as a percentage |
   | `Percent_Coverage` | Average coverage per strain, as a percentage |
   | `Coverage_Depth` | Average coverage depth |

   ```
   Strain_Name                                        Read_Fraction       Percent_Coverage  Coverage_Depth
   Acidaminococcus-fermentans-DSM-20731-MAF-2         0.0                 0                 0
   Akkermansia-muciniphila-ATCC-BAA-835-MAF-2         6.521739130434782   0.0376527         0.0004
   Alistipes-onderdonkii-DSM-19147-MAF-2              1.4492753623188406  0.00439328        0.0001
   Bacteroides-caccae-ATCC-43185-MAF-2                6.521739130434782   0.0387897         0.0004
   Bacteroides-cellulosilyticus-DSM-14838-MAF-2       22.463768115942027  0.0529593         0.000599636
   Bacteroides-coprocola-DSM-17136-MAF-2              2.898550724637681   0.0109683         9.75984e-05
   ...
   ```

2. **`*.ninjaMap.read_stats.csv`** — input read statistics

   | Column | Meaning |
   |---|---|
   | `File_Name` | Sample name |
   | `Reads_Aligned` | Aligned reads |
   | `Reads_wPerfect_Aln` | Perfectly aligned reads |
   | `Reads_wSingular_Votes` | Reads voted singular |
   | `Reads_wEscrowed_Votes` | Reads voted escrow |
   | `Discarded_Reads_w_Perfect_Aln` | Discarded perfectly aligned reads |

3. **`*.ninjaMap.strain_stats.csv`** — per-strain statistics

4. **`*.ninjaMap.votes.csv.gz`** — the raw voting record, singular and escrow

---

## Debug mode

`--debug 1` requires `--coverage 1`, which is the default; the pipeline refuses
to start if coverage has been turned off.
It writes two extra sets of per-strain files under `ninjaMap/debug/`:

- `singular/` — singular (primary) BAM, BAI and region BED per strain
- `escrow/` — escrow BAM, BAI and region BED per strain

Expect the run time to roughly double.

---

## Repository layout

| Path | Contents |
|---|---|
| `main.nf` | Entry point and workflow definition |
| `nextflow.config` | Parameters, resource labels, retry policy |
| `conf/aws_batch.config` | AWS Batch executor settings |
| `modules/` | Process definitions: pre-processing, ninjaMap, post-processing, housekeeping |
| `bin/` | The scripts the processes call |
| `assets/` | [`example_parameters.json`](assets/example_parameters.json), a template for `-params-file` |
| `data/` | Small paired-end test dataset, 702 read pairs |
| `docker_files/` | Container build |
| [`OPTIMIZATIONS.md`](OPTIMIZATIONS.md) | Every change from `nf-ninjamap`, with the behaviour it replaces |
| [`workflow.md`](workflow.md) | Workflow diagram |
<!--| `validation/` | Tier 1 local tests and the AWS Batch comparison against `nf-ninjamap3` | -->
