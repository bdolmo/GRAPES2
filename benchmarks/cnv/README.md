# CNV benchmarks

| Script | Purpose |
|---|---|
| `cnv_benchmark.py` | CNV injection benchmark on real BAMs of any panel or exome: injects CNVs with BAMulator, runs GRAPES2 before and after injection, and reports sensitivity, false calls and plots (`report.html`). Configs in `configs/`. |
| `train_single_exon_rf.py` | Trains the single-exon random forest (`ml_models/single_exon_rf.pkl`) from a benchmark's single-exon candidate traces, holding out whole samples for evaluation. |

Results: CREv4 exomes in `/media/bdelolmo/Lexar/Exomes_UDMMP/CREV4_benchmarks/cnv/`, AGILENT_GLOBAL_V2 in `/media/bdelolmo/Lexar/Exomes_UDMMP/AGILENT_GLOBAL_V2_BAMS/benchmarks/cnv/`. Open `INDEX.md` there first: it lists every dataset and every experiment with its question and conclusion.

## Folder layout

A **dataset** is made once: the simulated BAMs and what was put in them. An **experiment** compares GRAPES2 configurations on one dataset; it never changes the dataset, so the results of every experiment stay readable.

```
ROOT/
  INDEX.md                         every dataset and experiment (written by the benchmark)
  datasets/NAME/
    dataset.json                   samples, events, design options, code
    samples.tsv  truth.tsv         the samples and the simulated CNVs
    raw/calls/METHOD/SAMPLE/       GRAPES2 on the original BAMs
    simulated/bams/SAMPLE/         BAMulator BAMs (and configs/)
    simulated/calls/METHOD/SAMPLE/ GRAPES2 on the simulated BAMs
    raw/ and simulated/ also hold grapes_work/ (read depth reused by every method), logs/, runs/
  experiments/DATE_QUESTION/
    README.md                      question, dataset, methods, results, conclusion
    experiment.json  methods.tsv   the record: options, code and runtime of each method
    report.html  summary.tsv  events.tsv  calls.tsv  samples_metrics.tsv  single_exon_stages.tsv
    state/  config.json  benchmark.log
```

The calls stay in the dataset so that several experiments can compare the same method without copying it (the disk is exFAT: no links). A method name therefore means one GRAPES2 configuration in a dataset: calls are reused by name, and the benchmark stops when a name is reused with other options.

## CNV benchmark (`cnv_benchmark.py`)

```bash
# build a dataset only (samples, calls on the originals, design, BAMulator)
python3 benchmarks/cnv/cnv_benchmark.py dataset --config benchmarks/cnv/configs/crev4_no_offtarget.json \
    --dataset_dir ROOT/datasets/2026-12-07_standard

# an experiment (builds the dataset first when it is missing)
python3 benchmarks/cnv/cnv_benchmark.py run --config benchmarks/cnv/configs/crev4_no_offtarget.json \
    --dataset_dir ROOT/datasets/2026-12-07_standard --output ROOT/experiments/2026-12-09_hmm_matrix \
    --question "Which HMM transition matrix?" --baseline_method cohort_qual \
    --method standard="--hmm_transitions standard" --method conservative="--hmm_transitions conservative"

# rebuild the report and records, e.g. to write the conclusion
python3 benchmarks/cnv/cnv_benchmark.py report --output ROOT/experiments/2026-12-09_hmm_matrix \
    --conclusion "conservative: fewer false calls but loses 2-exon events; keep standard"

# rewrite INDEX.md
python3 benchmarks/cnv/cnv_benchmark.py index --root ROOT
```

- **Configs** (`configs/`): `crev4_no_offtarget.json` (19 CREv4 exomes, cohort and reference-panel methods; replicates of the GIAB individuals grouped in `crev4_sample_groups.tsv`), `crev4_large_events.json` (the same exomes, large and low-mappability events) and `globalv2.json` (the AGILENT_GLOBAL_V2 runs). Relative paths in a config are relative to the config file. `title` names the BAMs in the report.
- **Samples:** `--samples TSV` (header with `bam`, optionally `lab_id` and `run_id`), `--bam_dir DIR` (every `*.bam`), or `--run_json` (lab IDs; BAMs in `--bam_dir`, missing ones downloaded from `--server`). At least 10 samples.
- **BED:** the name column can be a gene symbol or Agilent names (`ref|GENE,ref|NM_...`); the first name that is not an accession is the gene. `track`/`browser` lines are skipped.
- **Methods:** GRAPES2 configurations, each in one of two modes. `cohort`: all BAMs in one GRAPES2 run, references from the same cohort. `per_sample`: one GRAPES2 run per BAM, for `--reference_panel` (GRAPES2 leaves out panel samples with the same name, so the original copy of a simulated BAM is never its reference). In a config: `"methods": {"NAME": {"args": [...], "mode": "per_sample"}}`; on the command line: `--method NAME[:per_sample]="ARGS"`. `--grapes_args` and `--sample_groups` go to every run. `--baseline_method NAME` uses the calls of NAME on the original BAMs for every method (only the simulated BAMs are run).
- **Design:** CN1 deletions and CN3 duplications by size class (1 exon to 1-10 Mb; on request also 11-50 and 51-100 targets, arm 10-50 Mb and low-mappability edges), breakpoints in introns or intergenic gaps, avoiding loci with a call on the original BAMs. `--events_per_sample` and `--size_weights` change the number and mix: every sample gets `--events_per_sample` events split in the `--size_weights` proportions (weights that add up to `--events_per_sample` are exact counts), deletions and duplications alternating within each size class. Two events of one sample are at least 5 targets apart, so one call cannot bridge them.
- **Simulation:** BAMulator removes or copies the reads of one haplotype and remaps the changed read pairs with BWA. Each sample's germline SNVs (bcftools, cached in `--snv_cache`, default `DATASET/snvs`) are phased at random so that the B-allele fraction changes as in a real CNV (see Known limits).
- **Resuming:** finished steps are recorded in `state/` of the dataset and of the experiment; methods with a `complete.json` are not run again, and `per_sample` methods also resume sample by sample. `--redo STEP` repeats a step and every later one: `samples`, `baseline`, `design` and `inject` change the dataset (and so every experiment on it); `injected` reruns the methods of this call on the simulated BAMs.

Outputs of an experiment: `events.tsv` (detection per event and method, with the furthest single-exon stage reached), `calls.tsv` (every call classified as injected / pre-existing / false / wrong type), `samples_metrics.tsv`, `summary.tsv`, `single_exon_stages.tsv`, `methods.tsv`, `README.md` and `report.html`. The report (`cnv_report.py`, charts from `../report_kit.py`) has an **Overview** (samples, simulated CNVs, sensitivity, precision and F1 for all calls and PASS calls, detection by size and by targets, outcome of each event, measured log2 ratio, sample noise, false calls per sample and single-exon stages) and **Calls (VCF)** (every GRAPES2 VCF record of each simulated BAM with its outcome: TP, FP, Pre-existing or Wrong type).

Evaluation rules: an event is detected when calls of the right type cover at least half of its analysed targets. A call is false when it overlaps no injected event and was not already called before injection. "PASS" counts only calls without a VCF filter.

Known limits:
- **B-allele fraction:** BAMulator gets each sample's germline SNVs, phased at random, through `bam_vcf.txt`, and events use the named haplotype `hap1`. A deletion then leaves one allele at each heterozygous SNV (0 or 1) and a duplication gives 1/3 or 2/3, so `Incompatible_BAF` judges them as real CNVs. The SNVs are called from the original BAM with `bcftools mpileup --no-BAQ | call` over the targets padded by 300 bp (QUAL ≥ 30, DP ≥ 10), because GRAPES2 tests every SNV in the span of a call, flanks included: one left out stays at 0.5 inside a deletion. The merged VCFs from NGS_APP are not used: they hold only a filtered subset of the GATK calls (about 700 variants per sample). The phased VCFs are cached as `SNV_CACHE/RUN/SAMPLE.snvs.bcftools.phased.vcf.gz`. Simulations made before 2026-12-02 kept SNVs at 0.5 inside deletions.
- With a single run, whole runs cannot be held out.

## Single-exon random forest (`train_single_exon_rf.py`)

```bash
python3 benchmarks/cnv/train_single_exon_rf.py --bench ROOT/experiments/EXPERIMENT [--method gc] [--write]
```

It trains on candidates that passed the target-level test, labelled true (at an injected event), false, or pre-existing (excluded from training). It reports held-out AUC, and true candidates kept at the same false-call burden as the current pipeline. `--write` saves the model with its threshold.
