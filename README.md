# GRAPES2

GRAPES2 calls copy-number variants (CNVs) from read depth and structural
variants (SVs) from breakpoints in targeted sequencing: gene panels, exomes and
other hybrid-capture designs. It takes BAM files and a BED of targets and
writes one VCF, BED, JSON and plot per sample.

GRAPES2 is the successor of [GRAPES](https://github.com/bdolmo/GRAPES), the
first version, which found SVs and CNVs in gene panels or exomes. GRAPES2 has improved both analysis: a new read-depth CNV caller (references chosen per sample, an HMM,
reference panels, sex chromosomes, single exons, Phred-scaled QUAL) and a new
breakpoint caller, GRAPES-SV2, with local assembly, read
realignment and genotyping. 

> **Status:** early development.

- [Quick start](#quick-start)
- [Concepts](#concepts): how a CNV is found, where references come from
- [The two commands](#the-two-commands)
  - [`reference`](#grapes2py-reference-build-a-panel-of-normals): build a panel of normals
  - [`call`](#grapes2py-call-find-cnvs-and-svs): find CNVs and SVs
- [How it works](#how-it-works)
- [How calls are scored](#how-calls-are-scored)
- [Output](#output)
- [Options of `call`](#options-of-call)
- [Details](#details): reference selection, sex chromosomes, off-target, single exons, PCA

## Quick start

```bash
git clone https://github.com/bdolmo/GRAPES2.git
cd GRAPES2
pip3 install -r requirements.txt
python3 install.py                                   # mappability tracks and GIAB mask
GRAPES_HTSLIB_ONLY=1 bash bin/TargetDepth/build_htslib.sh
make -C bin/grapes_sv -j4                             # breakpoint caller (--breakpoint)

python3 grapes2.py call --bam_dir bams/ --bed targets.bed \
  --output_dir out/ -f hg19.fa -g hg19
```

This calls CNVs in all the BAMs of `bams/`, each sample using the others as
references. Read [Concepts](#concepts) and [The two commands](#the-two-commands)
next.

Needs Linux, Python 3.10, `bedtools` and `samtools` on `PATH`, and a C++17
toolchain with OpenMP, `pkg-config`, HTSlib >= 1.17 and the compression
development libraries.

### Docker

```bash
docker build -t grapes2 -f docker/dockerfile .
docker run --rm \
  -v /path/to/mappability:/usr/src/app/GRAPES2/annotations/mappability:ro \
  -v /path/to/data:/data \
  grapes2 python grapes2.py call --bam_dir /data/bams --bed /data/targets.bed \
    --output_dir /data/out -f /data/hg19.fa -g hg19
```

The image does not contain the mappability tracks (~460 MB for hg19 and hg38):
download them once on the host with `python3 install.py` and mount the folder.
The GIAB mask (`annotations/mask/`, ~60 MB) goes into the image if
`install.py` downloaded it before the build.

## Concepts

### CNV detection using depth of coverage
In targeted sequencing, the number of reads on a target depends on the copy
number, but also on how well the target is captured, its GC content and its
mappability. Those effects are much larger than the effect of losing one copy,
and they are the same in every sample sequenced with the same kit and protocol.
So GRAPES2 never looks at a sample alone. It compares it with **references**:
samples with a similar depth profile.

```
  sample depth  ──┐
                  ├──►  log2(sample / references)  ──►  segments  ──►  CNV calls
  reference depth ┘           per target                (HMM)          QUAL, FILTER
```

For each target, the log2 ratio is about 0 when the sample has the expected
copies, −1 for a heterozygous deletion (1 copy of 2) and +0.58 for a
duplication (3 copies of 2). The HMM groups neighbouring targets with the same
change into one call; single targets get their own test.

### Where references come from

| Source | How | When to use it |
|---|---|---|
| **The run itself** (cohort) | every BAM of a `call` run is a candidate reference for the others | runs with about 10 or more samples of the same kit |
| **A reference panel** | normal samples stored once with `grapes2.py reference create` | small runs, single samples, or a stable set of normals across runs |
| **Both** | `call --reference_panel`: run and panel samples compete; the best-correlated ones are used | the most robust choice when a panel exists |

Each sample uses up to 10 references (`--max_reference_samples`), the ones
whose depth correlates best with it. It needs at least 3.

## The two commands

GRAPES2 has two commands:

| Command | What it does | Run it |
|---|---|---|
| `grapes2.py reference` | builds, extends and inspects a **reference panel**: depth profiles of normal samples, with per-target noise and filters | once per capture kit (and again to add samples) |
| `grapes2.py call` | finds **CNVs** (and, with `--breakpoint`, **SVs**) in your samples and writes VCF, BED, JSON and plots | for every run or sample |

```
  normal BAMs ──► reference create ──► mypanel.grapes2.ref.parquet ─┐
                                                                     ▼
  sample BAMs ───────────────────────────────────────────────────► call ──► VCF, BED, JSON, plots
```

The panel is optional: `call` works on a run alone. The word `call` is optional
too, so `grapes2.py --bam_dir ...` (the older form) still works.

## `grapes2.py reference`: build a panel of normals

A reference panel is one file (`NAME.grapes2.ref.parquet`) with the depth of
normal samples on every target of one BED, already normalized, plus how noisy
each target is. With it you can call a single sample, and targets that are
unreliable in your lab are left out of every run.

### Choosing the normal samples

- **Same BED, genome build and lab protocol** as the samples you will call.
  Depth profiles change with the capture kit, the library preparation and the
  sequencer.
- **Without known CNVs** in the genes of interest. A CNV in one normal has
  little effect (references are combined with a median), but the panel should
  describe normal copy number.
- **Both sexes** if you want chrX calls: sex chromosomes use same-sex
  references when there are enough.
- **More is better.** Target noise is measured across the panel samples, and
  each called sample chooses its references among them.

### `reference create`

```bash
python3 grapes2.py reference create \
  --bam_dir normals/ --bed panel.bed -f hg19.fa -g hg19 \
  -o panels/ -n mypanel -t 8
```

What happens:

1. **Depth.** Reads are counted on every target (and, with `--offtarget`, in
   off-target bins), then normalized by library size and GC, as in `call`.
2. **Sample QC.** Samples whose mean correlation with the others is below
   `--min_sample_correlation` (0.85), or whose noise is an outlier, are left
   out (`--keep_outliers` keeps them). Sex is inferred for each sample.
3. **Target statistics.** Mean, median, SD, MAD, `cv` and `robust_cv` of each
   target across the samples, with chrX/chrY on a diploid scale per sex.
4. **Target filter.** Each target gets `PASS` or one or more flags. Flagged
   targets are left out when calling with the panel.

| Flag | Meaning | Option |
|---|---|---|
| `HIGH_CV` | too variable across normals: a CNV there could not be told from noise | `--cv_metric` (`robust_cv`), `--max_cv` (0.25) |
| `NO_COVERAGE` / `LOW_COVERAGE` | median raw reads 0 / below 20; below ~16 reads, counting noise alone exceeds a CV of 0.25 | `--min_median_reads` (20) |
| `FEW_SAMPLES` | fewer than 3 samples with a usable value | |
| `EXTREME_GC`, `LOW_MAPPABILITY` | only when asked | `--min_gc`, `--max_gc`, `--min_mappability` |

`robust_cv` (MAD/median) is the default because it ignores the odd normal that
carries a CNV; `cv` (SD/mean) does not.

Outputs in `panels/`:

| File | Contents |
|---|---|
| `mypanel.grapes2.ref.parquet` | the panel: targets, statistics, raw and normalized depth per sample, metadata |
| `mypanel.targets.tsv` | one line per target with its statistics and filter |
| `mypanel.samples.tsv` | one line per sample: sex, coverage, correlation, noise, QC |
| `mypanel.target_cv.png` | distribution of target noise |
| `mypanel.sample_correlation.png` / `.tsv` | clustered correlation between the normals, with sex and QC: batches and outliers stand out |

The read counts stay in the output folder, so running `create` again on the
same BAMs with other thresholds (and `--force`) does not read the BAMs again.

To call large CNVs from off-target reads in single samples, build the panel
with `--offtarget` (and the same `--offtarget_bin_size` you will use).

### `reference info`

Summarizes a panel: how it was built, how many targets pass and why the others
fail, and the samples.

```bash
python3 grapes2.py reference info panels/mypanel.grapes2.ref.parquet
```

```
Reference panel : mypanel  (panels/mypanel.grapes2.ref.parquet)
Genome / BED    : hg19  panel.splitted.bed  (md5 1f56...)
Normalization   : gc_smooth_v3
Target filters  : robust_cv <= 0.25, median reads >= 20, median depth >= off, GC off-off, mappability >= off

Targets: 255676/268394 PASS
  PASS            255676
  HIGH_CV         12308
  LOW_COVERAGE    5514
  NO_COVERAGE     1059
  FEW_SAMPLES     188
  robust_cv (PASS targets): median 0.096, p95 0.182

Off-target      : not included (build with 'reference create --offtarget')

Samples: 19/19 included
```

A target can carry several flags, so the flag counts can add up to more than
the failing targets.

### `reference add`

Adds new normal samples to a panel without reading the old BAMs again:

```bash
python3 grapes2.py reference add --panel panels/mypanel.grapes2.ref.parquet \
  --bam_dir new_normals/ -o panels_v2/ -n mypanel_v2
```

Only the new BAMs are counted and normalized (normalization is per sample, so
the stored samples keep their values). Sample QC, target statistics and filters
are computed again over all samples, with the panel's BED, genome, thresholds
and chrX calibration. Samples already in the panel are refused. The result is a
new file: the original panel is never modified.

### Using a panel

```bash
python3 grapes2.py call --bam_dir patient.bam.list --bed panel.bed \
  -o out/patient -f hg19.fa -g hg19 \
  --reference_panel panels/mypanel.grapes2.ref.parquet
```

The panel must come from the same BED and genome build. Its samples join the
run samples as candidate references, its flagged targets are removed
(`*.panel.excluded.targets.bed`; `--keep_panel_filtered_targets` keeps them),
and its chrX/chrY depth is scaled to each sample's sex. The VCF header records
the panel and its MD5.

The SQLite baseline database of earlier versions (`--use_baseline_db`) was
removed. It stored only median depths and cannot be converted: build a panel
from the normal BAMs.

## `grapes2.py call`: find CNVs and SVs

`call` takes BAMs and a BED, chooses references for each sample, and writes the
calls. The steps are in [How it works](#how-it-works) and the scoring in
[How calls are scored](#how-calls-are-scored).

```bash
python3 grapes2.py call --bam_dir run_2026_11/ --bed panel.bed \
  -o out/run_2026_11 -f hg19.fa -g hg19 -t 8
```

- `--bam_dir`: a folder of BAMs, or a text file with one BAM path per line.
  Sample names come from the `SM` tag of the read group (the file name when a
  BAM has no single, unique `SM`).
- All BAMs of a run are one cohort: each is a candidate reference for the
  others. Without a panel, a run needs at least 4 samples (3 references each);
  10 or more works better.
- Re-running into the same output folder reuses the steps that are still
  current; `--force` recomputes everything.

### Examples

**With a reference panel**, for small runs or a single sample:

```bash
python3 grapes2.py call --bam_dir run/ --bed panel.bed -o out/ -f hg19.fa -g hg19 \
  --reference_panel panels/mypanel.grapes2.ref.parquet
```

**CNVs and SV breakpoints in one VCF.** `--breakpoint` adds deletions,
duplications, inversions, insertions and translocations from split reads, soft
clips and discordant pairs. A breakpoint call and a CNV of the same event
become one record, with the breakpoints of the breakpoint call when it passes.

```bash
python3 grapes2.py call --bam_dir run/ --bed panel.bed -o out/ -f hg19.fa -g hg19 \
  --breakpoint
```

**Your germline VCF for the SNV check**, instead of a pileup of the BAM:

```bash
python3 grapes2.py call --bam_dir run/ --bed panel.bed -o out/ -f hg19.fa -g hg19 \
  --snv_vcf cohort.vcf.gz          # bgzipped and tabix-indexed
```

**Exomes: large CNVs and aneuploidies from off-target reads.** The reads
between targets fill the gaps, which resolves events of about 1 Mb and more:

```bash
python3 grapes2.py call --bam_dir exomes/ --bed exome.bed -o out/ -f hg19.fa -g hg19 \
  --offtarget
```

**Replicates of the same person** must not be references for each other, or
they cancel each other's CNVs. Technical replicates are detected
automatically; list the rest in a `sample<TAB>group` file:

```bash
python3 grapes2.py call --bam_dir run/ --bed panel.bed -o out/ -f hg19.fa -g hg19 \
  --sample_groups replicates.tsv
```

**Mosaic SVs**, present in part of the cells:

```bash
python3 grapes2.py call --bam_dir run/ --bed panel.bed -o out/ -f hg19.fa -g hg19 \
  --breakpoint --sv_min_vaf 0.05
```

**Per-exon plots of some genes:**

```bash
python3 grapes2.py call --bam_dir run/ --bed panel.bed -o out/ -f hg19.fa -g hg19 \
  --plot_gene PMS2,MSH2
```

**Large events in one piece (experimental).** The multiscale HMM calls
arm-level and 1-10 Mb events as one call instead of fragments:

```bash
python3 grapes2.py call --bam_dir exomes/ --bed exome.bed -o out_multiscale/ \
  -f hg19.fa -g hg19 --segmentation multiscale
```

### Reading the results

```bash
bcftools view -f PASS out/SAMPLE/SAMPLE.GRAPES2.vcf               # PASS calls
bcftools query -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%QUAL\t%FILTER\n' \
  out/SAMPLE/SAMPLE.GRAPES2.vcf                                   # one line per call
cat out/SAMPLE/SAMPLE.GRAPES2.pass.bed                            # PASS calls as BED
cat out/run_2026_11/run_2026_11.all.calls.bed                     # all samples
```

Start with the sample QC in the VCF header (`##SAMPLE=...QC=PASS`): a sample
with poorly correlated references or high noise gives less reliable calls.
Then look at the PASS calls, their `QUAL`, `CN` and, for deletions,
`BAF_COMPAT_SNV`. The genome-wide plot shows whether a call stands out from
the noise of the sample. All files are listed in [Output](#output).

## How it works

1. **Depth.** Reads are counted per target and, with `--offtarget`, per
   off-target window.
2. **Normalization.** Depth is scaled by library size and corrected for GC with
   a smooth per-sample curve. Targets that are noisy across the references are
   removed (`--max_target_cv`).
3. **References.** Each sample takes the run and panel samples whose depth
   profile correlates best with it (up to 10).
4. **Ratios.** log2 of the sample's depth over its references, per target, with
   the expected copy number of each region (sex chromosomes, PARs).
5. **Segmentation.** An HMM with five copy-number states (CN0-CN4) and
   negative-binomial emissions finds the multi-target CNVs (Viterbi path), and
   gives each target the probability of each state. A gain or loss state
   continues at the next target with probability 0.95 (0.5 up to 1.2.1), so a
   single discordant target does not split a long CNV.
6. **Single exons.** On panels up to `--single_exon_cnv_target_limit` (10,000)
   targets, each target is also tested alone against its own references,
   because the HMM smooths lone targets back to normal. Exomes get no
   single-exon calls unless `--single_exon_cnv` is given: there they are
   mostly false positives.
7. **Breakpoints** (`--breakpoint`). We have developed a specialized tool,
   GRAPES-SV2, to collect split reads, soft clips, indels and discordant pairs,
   assemble them with fermi-lite, align the contigs over the junction and
   genotype it.
8. **Scoring and filters.** QUAL, FILTER and quality fields for each call
   (next section), the SNV check, and the merge of CNVs with breakpoints.
9. **Output.** Per-sample VCF, BED, JSON and plot; a cohort table of all calls.

## How calls are scored

Every call has a **QUAL** (Phred scale) and a **FILTER**. QUAL is
`-10·log10(1 − P)`, where P is the probability that the call is right: QUAL 10
is P = 0.9, QUAL 20 is P = 0.99, capped at 999. A call is `PASS` when no filter
applies. The VCF keeps the filtered calls; the PASS BED and the cohort table do
not.

| FILTER | Calls | Meaning |
|---|---|---|
| `LowQual` | all | QUAL below 10 |
| `Recurrent` | single-exon CNVs | the same event in more than 10% (and at least 2) of the other samples of the run and panel; usually an artefact |
| `Incompatible_BAF` | one-copy deletions | fewer than 80% of the SNVs inside fit a deletion (see [BAF](#including-baf-information)) |
| `Blacklist`, `LowComplexity` | breakpoints | a breakpoint in the blacklist, or low-complexity sequence (including a deletion or duplication inside a tandem repeat, where the homology is at least as long as the event) |

### Multi-exon CNVs (HMM)

1. The Viterbi path of the HMM gives the segments. A segment becomes a call
   when its log2 ratio passes the deletion or duplication cutoff (−0.6 and 0.4),
   its z-score is at least 2.58, and the mean posterior probability of the
   called state is at least 0.5.
2. **QUAL** is derived from the posterior probability of a copy-number change
   in the direction of the call (any loss for a deletion, any gain for a
   duplication), averaged over the targets of the call. The posterior of the
   exact copy number would be lower when the HMM hesitates between three and
   four copies, although it is certain of the gain.
3. A **quality score** (0-1) decides which calls are reported at all (threshold
   0.5). It is a weighted score, not a probability:

| Component | Weight | What it measures |
|---|---|---|
| Signal fit | 0.30 | agreement of the log2 ratio with the value expected for the called copy number |
| State posterior | 0.25 | posterior probability of the called state |
| Dispersion | 0.20 | spread of the log2 ratios within the call |
| Target support | 0.15 | number of targets (saturates at about 10) |
| Sample quality | 0.10 | sample noise, number of calls and correlation with its references |

So the quality score decides whether a call is reported, and QUAL whether it is
`PASS`.

Reported in INFO: `CN_POSTERIOR` (basis of QUAL), `HMM_POSTERIOR`,
`CNV_QUALITY` and its components (`SIGNAL_FIT`, `DISPERSION_SCORE`,
`EVENT_STD`, `ROI_SUPPORT`, `SAMPLE_QUALITY`).

### Single-exon CNVs

1. The log2 ratio of each target is compared with the variability of its own
   references at that target, estimated by leave-one-out. This gives a target
   z-score and a posterior probability for zero to four copies, with a prior of
   97.6% on the expected copy number.
2. A candidate needs a log2 ratio beyond the cutoffs, an absolute z-score of at
   least 3, a posterior probability of change of at least 0.9, at least three
   references with depth, and no overlap with a multi-exon call.
3. When per-base coverage is available (panels of up to 10,000 targets), the
   candidate must also hold base by base, and a random forest decides which
   candidates are reported.
4. **QUAL** is the probability of a change in the direction of the call, from
   the target z-score, the reference spread and the number of references, with
   Student-t tails, so that a target with few references is not over-trusted.
5. Targets that show the same event in many other samples are flagged
   `Recurrent`.

The quality score uses other weights: signal fit 0.32, state posterior 0.20,
per-base support 0.23, reference spread 0.15, sample quality 0.10.

Reported in INFO: `TARGET_Z`, `TARGET_SD`, `TARGET_REFS`, `CN_POSTERIOR`,
`SE_SCORE`, `PERBASE_SUPPORT`, `RECURRENCE`.

### SV breakpoints (`--breakpoint`)

1. **Evidence.** Split reads, soft-clipped reads, reads that carry the variant
   as an indel in their alignment, and discordant read pairs. Pairs only
   slightly longer than expected are ignored: at panel depth, the tail of the
   fragment-length distribution looks like a deletion.
2. **Support.** A candidate needs at least three distinct fragments, each
   counted once.
3. **Assembly.** The reads around both breakpoints are assembled with
   [fermi-lite](https://github.com/lh3/fermi-lite), without error correction or
   pruning of low-coverage branches, so SVs supported by few reads are not
   lost. An alternative overlap assembler is available: its assembly step is
   faster, but a whole run is not, and it uses more memory.
4. **Alignment.** Each contig is aligned across both breakpoints at once, with
   anchors of at least 30 bases. The call is discarded when either side of the
   contig aligns equally well elsewhere within 500 bp: a junction in a repeat
   cannot be placed.
5. **Read counts.** Supporting fragments are counted once each, by their
   strongest evidence: split read, soft clip, discordant pair or indel. Reads
   near the junction are also realigned to the variant and reference
   haplotypes; reads that fit the variant better count towards the genotype
   only, so realigned reads alone never make a call.
6. **Genotype and QUAL.** Binomial likelihoods of the three genotypes, with
   alternate allele fractions of 0.01, 0.5 and 0.99 (0.25 for the heterozygote
   when one breakpoint lies outside the targets without reference reads). The
   genotype is the most likely one, its quality the Phred-scaled margin to the
   second, and QUAL the Phred-scaled evidence against the homozygous reference
   genotype. QUAL below 10 is `LowQual`; homozygous reference calls are not
   reported.
7. **Mosaic SVs.** With a minimum variant allele fraction, a variant passes from
   that fraction, as a heterozygote with genotype quality 0 and QUAL against a
   1% error rate.

Breakpoints in GIAB difficult regions are flagged: a warning, not a filter.

Reported in INFO: `SUPPORT` = `SR` + `SC` + `PE` + `INDEL`, `MASKED`; FORMAT:
`GT`, `GQ`, `AD`. Details: [bin/grapes_sv/README.md](bin/grapes_sv/README.md).

### Combining read depth and breakpoint-based calls

With `--breakpoint`, the same deletion or duplication can be seen in two
independent ways, and each one sees something the other cannot:

- **Read depth** estimates *copy number*. Read counts are proportional to the
  number of copies of the template, so a heterozygous deletion of exons 3-5
  reduces the normalized depth of those exons to about half (log2 ratio ≈ −1).
  Because only the targeted regions are sequenced, however, the resolution of
  a depth-based call is limited by the spacing of the targets: the proximal
  breakpoint can only be placed between exons 2 and 3, and the distal one
  between exons 5 and 6. The intronic sequence in between is not observed.
- **Breakpoint reads** resolve the *novel junction* created by the
  rearrangement. Reads that span the junction (split and soft-clipped reads)
  and read pairs whose mates map on either side of it (discordant pairs)
  locate both breakpoints at base-pair resolution, often within introns, and
  can reveal microhomology or inserted sequence at the junction. They report
  the presence of the junction and its allele fraction, but not the copy
  number of the affected segment.

A breakpoint deletion or duplication and a CNV of the same type that each cover
at least half of the other are **one event**, written as one VCF record:

| From the breakpoint call | From the CNV call |
|---|---|
| identifier, genotype and junction read counts | copy number, log2 ratio and quality fields |

The rest depends on whether the breakpoint call is **clear**: it passes every
filter.

| | Clear breakpoint call | Filtered breakpoint call (low complexity or low quality) |
|---|---|---|
| Coordinates | the breakpoints and their confidence intervals: precise when an assembled contig refined them, imprecise from discordant pairs only | those of the CNV, flagged imprecise |
| QUAL | sum of the two QUALs, capped at 999 | the higher of the two |
| FILTER | the filters of the CNV call (BAF, recurrence), plus `LowQual` if the sum is below 10 | `PASS` if either call passes |
| SNVs | measured again between the breakpoints | those of the CNV call |

The sum holds for independent evidence: the event is wrong only if both calls
are, 1 − P = (1 − P<sub>depth</sub>) × (1 − P<sub>breakpoint</sub>). A CNV of
QUAL 4 confirmed by a breakpoint call of QUAL 12 is `PASS` with QUAL 16. Even
from discordant pairs only, the breakpoints are closer to the event than the
ends of the CNV, which are the targets around it. A filtered breakpoint call may
come from the same artefact as the depth change (a paralog or a repeat), so it
neither moves the CNV nor adds to its QUAL.

Not every event is seen both ways:

- **Only by depth:** the breakpoints fall in introns or between genes, outside
  the captured sequence, so no read crosses them.
- **Only by breakpoints:** events too small to change the depth of a whole
  target, and **balanced** rearrangements (inversions and translocations), which
  move DNA without changing the number of copies.

Reported in INFO: `ALGORITHMS` (`depth`, `breakpoint` or both), `EVIDENCE`
(`RD` read depth, `SR` split or clipped reads, `PE` discordant pairs),
`DEPTH_QUAL` and `BREAKPOINT_QUAL` (the QUAL of each caller), `PRECISE` or
`IMPRECISE`, `CIPOS`, `CIEND`.

### Including BAF information

The B-allele fraction (BAF) of heterozygous SNVs shows whether a CNV is real.
A deletion leaves one allele, so the SNVs inside are near 0 or 1. A duplication
(CN3) moves them to 1/3 or 2/3.

- **Source.** The germline VCF of the sample when one is given (bgzipped,
  tabix-indexed, ideally with intronic padding): passing SNVs that carry the
  alternate allele, with at least 10 reads. It can be one multi-sample VCF or a
  table of sample and VCF. Otherwise, a pileup of the BAM: more than 30 reads,
  more than 10 with the alternate allele, mapping quality 50, base quality 20.
- **Kept.** SNVs between the start and end of the call with a BAF of at least
  0.2. Duplications leave out SNVs at BAF 1.
- **Reported.** The SNVs, their mean BAF, and the fraction that fits the copy
  number (BAF ≥ 0.8 for a deletion, 1/3 or 2/3 for three copies, 1/2 for four).
- **Filter.** A one-copy deletion in a diploid region is flagged
  `Incompatible_BAF` when fewer than 80% of its SNVs fit. Gains are annotated,
  not filtered.

BAF is a check after calling: it changes neither the HMM, nor QUAL, nor the
quality score. With a clear breakpoint call, the SNVs are taken between the
breakpoints instead (see the previous section).

Reported in INFO: `SNV` (`POS_REF_ALT_REFDEPTH_ALTDEPTH_COMPATIBLE`), `MBAF`,
`BAF_COMPAT_SNV`; the header line `##GRAPES2_snv_source=` says which source was
used. Option: `--snv_vcf`.

## Output

In `<output_dir>/<sample>/`:

| File | Contents |
|---|---|
| `<sample>.GRAPES2.vcf` | All calls with QUAL and FILTER: CNVs and, with `--breakpoint`, breakpoint calls |
| `<sample>.GRAPES2.pass.bed` | PASS calls of the VCF |
| `<sample>.GRAPES2.bed` / `.cnv.bed` | CNV calls with their quality fields |
| `<sample>.GRAPES2.json` | Sample summary: QC, sex, references, method, calls |
| `<sample>.ratios.bed` | log2 ratio per target |
| `<sample>.GRAPES2.segments.bed` | Every HMM segment, neutral ones included: targets, genes, expected and called copy number, median log2 ratio, mean and lowest posterior of the segment's state, and the mean probability of each copy number (`p_cn0`-`p_cn4`) |
| `<sample>.GRAPES2.targets.bed` | The same per target: genes, GC, mappability, log2 ratio, copy number, posterior, `p_cn0`-`p_cn4` and the `segment_id` of its segment |
| `<sample>.GRAPES2.single_exon_candidates.tsv` | Every target with some signal, the furthest stage it reached and why it stopped |
| `<sample>.GRAPES2.breakpoints.vcf` | Breakpoint calls alone (`--breakpoint`) |
| `<sample>.GRAPES2.breakpoints.evidence.tsv` / `.candidates.tsv` / `.contigs.fa` / `.metrics.json` | Breakpoint reads, candidates, contigs and run counts |
| PNG | Genome-wide log2-ratio plot |

In `<output_dir>/`: `<name>.all.calls.bed` (calls of all samples), and
`<name>.noisy.excluded.targets.bed` / `.windows.bed` (targets removed as noisy).

Intermediate files (coverage, counts, normalization, `tmp/`) are removed after
a successful run; `--keep_intermediate_files` keeps them. A failed run keeps
them, and never replaces previous outputs with half-written ones.

### Run identity and sample QC

The VCF header and the JSON say how the calls were made and how reliable the
sample is:

```
##GRAPES2=<Version=...,Normalization=gc_smooth_v3,Ratio=sex_matched_nanmedian_v4,ReferencePanel=mypanel,PanelMD5=...>
##SAMPLE=<ID=RB44292,Sex=Female,Karyotype=XX,...,QC=PASS,QCReasons=none,References=10,MeanReferenceCorrelation=0.97>
```

Sample QC is `FAIL` with fewer than `--min_reference_samples` references;
`WARN` with reference correlation below 0.90, log2 noise above 0.30, unknown
or atypical sex, or missing off-target references; `PASS` otherwise.

## Options of `call`

`python3 grapes2.py call --help` lists all of them; the options of `reference` are in [its section](#grapes2py-reference-build-a-panel-of-normals).

| Option | Default | |
|---|---|---|
| `--bam_dir`, `--bed`, `--output_dir`, `-f`, `-g` | required | BAMs, targets, output folder, FASTA, `hg19`/`hg38` |
| `-t`, `--threads` | 4 | |
| `--reference_panel` | | panel `.parquet` from `reference create` |
| `--sample_groups` | | TSV `sample<TAB>group`: same group, never references for each other |
| `--min_reference_correlation` | 0.85 | Spearman correlation a reference needs |
| `--min_reference_samples` / `--max_reference_samples` | 3 / 10 | |
| `--offtarget` / `--offtarget_bin_size` | off / 100000 | off-target windows for large CNVs |
| `--upper_del_cutoff` / `--lower_dup_cutoff` | −0.6 / 0.4 | log2 ratio to call a deletion / duplication |
| `--min_zscore` | 2.58 | |
| `--min_cnv_quality` | 0.5 | `CNV_QUALITY` to report a call |
| `--min_size` | 10 | minimum reported CNV size, in bp |
| `--max_target_cv` | 0.25 | remove targets noisier than this across references |
| `--min_gc` / `--max_gc` | off | GC bounds for final calls |
| `--skip_single_exon_cnv` | | no single-exon calls |
| `--single_exon_cnv` | | single-exon calls with per-base confirmation at any panel size, exomes included (by default only up to `--single_exon_cnv_target_limit`, 10,000 targets) |
| `--snv_vcf` | | germline VCF for the SNV check |
| `--breakpoint` | off | SV breakpoint calling |
| `--sv_min_support` / `--sv_min_mapq` / `--sv_min_clip` | 3 / 20 / 15 | |
| `--sv_min_size` / `--sv_max_size` | 15 / 1000000 | same for every SV type |
| `--sv_min_vaf` | 0 | accept breakpoints in part of the cells from this fraction |
| `--sv_min_cnv_overlap` | 0.5 | reciprocal overlap for a breakpoint and a CNV to be one event |
| `--sv_assembler` | `fermi` | or `overlap` |
| `--plot_gene` | | per-exon plots of these genes |
| `--keep_intermediate_files` / `--force` | | keep intermediates / recompute everything |

**Experimental** (for comparison):

| Option | Default | |
|---|---|---|
| `--segmentation` | `hmm` | `multiscale`: each copy number has focal, regional and broad states (expected 2, 20 and 500 targets), so large events stay in one piece |
| `--hmm_transitions` | `standard` | `conservative`: the normal state stays with probability 0.99 instead of 0.908. Every row of both matrices sums to 1 |
| `--hmm_cnv_persistence` | 0.95 | probability that a gain or loss state continues at the next target |
| `--hmm_outlier_weight` | 0 | weight of an outlier component in the emissions, so one discordant target cannot split a CNV (e.g. 0.01; costs short events) |
| `--min_hmm_mappability` | 0 | leave targets below this mappability (%) out of the HMM, so a CNV continues across segmental duplications |
| `--experimental_pca` | off | PCA denoising instead of GC correction; see [PCA](#experimental-pca-denoising) |
| `--sv_remapper` | `jump` | `chain`: when an SV contig chains into three pieces or more, also align it through one window per piece. For short inversions and other contigs with two junctions; simple SVs are called as with `jump` |

## Details

### Reference selection

References are chosen by Spearman correlation of GC-normalized depth over
autosomal targets (PASS targets only, with a panel): the best
`--max_reference_samples` above `--min_reference_correlation`. A second
correlation, after removing the shared capture profile, is written to
`correlation.residual.tsv` and finds technical replicates, which are never
paired. Four or more linked samples are treated as a batch and can be
references for each other. Independent libraries of the same person are not
reliably detectable from coverage: list them in `--sample_groups`.

### Sex chromosomes

Sex is inferred from coverage: the chrX/autosome ratio (PARs excluded) gives
0-4 chrX copies, and chrY is absent (≤ 0.05), present (≥ 0.15) or ambiguous.
Panels with too few chrX (< 10) or chrY (< 3) targets use MAPQ ≥ 20 reads in
uniquely mappable off-target windows (`annotations/sex/`). Off-target chrY has a
background that overlaps between sexes, so there it counts as present only from
0.35, and in between the sex follows the chrX copies. chrX ratios are
calibrated on the cohort (or the panel), because capture designs differ in
chrX efficiency. XXY and 45,X samples show as chrX gains or losses.

| Region | Expected CN (XX) | Expected CN (XY) |
| --- | --- | --- |
| Autosomes, X PAR1, X PAR2 | 2 | 2 |
| X non-PAR | 2 | 1 |
| Y non-PAR | 0 | 1 |

- X non-PAR uses same-sex references when there are at least three; otherwise
  references of the other sex scaled 1:2. X PARs use same-sex references.
- Y non-PAR: XY samples use XY references; XX samples get no chrY calls,
  neither from depth (no copies expected, so no segment or target is called)
  nor from breakpoints (with `--breakpoint`, a female's calls with a breakend
  on chrY, at `POS` or `CHR2`, are left out of the final VCF; they stay in
  `<sample>.GRAPES2.breakpoints.vcf`).
- Y PAR is excluded. Targets crossing a PAR boundary are not used, and segments
  never cross one.

Reported `CN` is the biological copy number: an XY non-PAR gain is `CN=2`.
The VCF has `EXPECTED_CN`, `PLOIDY_REGION` and haploid `GT` on XY non-PAR
calls.

### Off-target analysis

With `--offtarget`, reads outside the targets (padded by 1 kb, blacklist
excluded; primary, non-duplicate, MAPQ ≥ 20) are counted in bins of
`--offtarget_bin_size` bp. Bins are merged into windows of about 500 reads for
the run's 25th-percentile sample (100 kb to 5 Mb), so deep runs get finer
windows. Windows are GC-normalized like targets and segmented together with
them. Resolution is about three windows (1-1.5 Mb in typical exomes).

A panel built with `reference create --offtarget` makes off-target analysis
work for single samples; it fixes the bin size. Without one, runs with fewer
than `--min_reference_samples` + 1 samples skip it with a warning.

### Single-exon CNVs, in detail

- **Target noise.** Each reference is compared with the median of the other
  references at the target (leave-one-out log2). Their median is the expected
  value and 1.4826·MAD the spread, shrunk towards the sample's typical target
  SD (weight of 5 references) and floored at 0.05. With `--experimental_pca`,
  each reference is corrected by a PCA fitted on the others, so the spread is
  not understated.
- **Recurrence.** The same target is checked in every other run and panel
  sample (needs at least 5); `RECURRENCE=n/N` is always reported.
- **Per-base confirmation.** With per-base coverage and at least 3 in-run
  references: per-base log2 past the cutoffs, |per-base z| ≥ 2.5, and the
  references agree at exon level (spread of their per-exon medians ≤ 0.25).
  Panels up to `--single_exon_cnv_target_limit` (10,000) targets get it by
  default; panel-only references get the target-level calls, and exomes no
  single-exon calls. Only
  the targets around each sample's candidates are read again, base by base.
- INFO: `TARGET_Z`, `TARGET_SD`, `TARGET_REFS`, `CN_POSTERIOR`, `RECURRENCE`,
  `SE_SCORE`. The JSON field `single_exon_trace` counts targets per stage.

### Experimental PCA denoising

`--experimental_pca` replaces GC correction with PCA on each sample's selected
references: the reference components are fitted without the sample, the sample
is projected onto them (Huber regression, so its own CNVs weigh little), and
they are removed from both. Only on-target autosomes are corrected. It needs 5
references and 50 qualified targets; otherwise the sample keeps ordinary
normalization, with the reason in QC.

`--pca_components auto` chooses the number of components per reference set:
it holds out each reference, injects synthetic deletions and duplications of
several sizes, and keeps the smallest count that reduces noise (≥ 10%,
`--pca_min_noise_reduction`) while keeping ≥ 90% of the injected signal
(`--pca_min_cnv_retention`). If none passes, nothing is removed. Reports are in
`<name>.pca.qc.json` and in each sample's JSON (`pca_denoising`).

PCA can remove real signal, especially CNVs common among the references.
Compare `--pca_components 0`, `1`, `2` and `auto` against known CNVs before
using it.

## Repository layout

```
grapes2.py      command line and pipeline
modules/        analysis modules (normalization, segmentation, calling, VCF, ...)
bin/            read counting, SNV pileup and the breakpoint caller
annotations/    mappability, blacklist, GIAB mask, chromosomes, sex windows
ml_models/      single-exon random forest
docker/         Dockerfile
install.py      downloads the annotation tracks
test/           tests (python3 -m pytest -q test)
```

## License

TODO
