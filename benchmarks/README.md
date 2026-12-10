# Benchmarks (internal)

Research benchmarks of GRAPES2, separate from the calling code. Each one inserts
known variants into real BAMs with BAMulator, calls them, and measures what is
found. They are for development decisions (is an option worth it? did a change
break something?), not for users, so the main [README](../README.md) does not
describe them.

| Folder | What it measures | Details |
|---|---|---|
| [`cnv/`](cnv/README.md) | CNV calling by depth: sensitivity by size class, false calls, QUAL, single exons | `cnv_benchmark.py`, `cnv_report.py`, `train_single_exon_rf.py` |
| [`sv/`](sv/README.md) | breakpoint calling (`grapes_sv2`): deletions, duplications, inversions, translocations | `sv_benchmark.py`, `sv_report.py` |

`report_kit.py` holds the HTML and plotting code shared by both reports, and
`config_file.py` reads the JSON configs (`--config`; keys are option names).

## Data

| Assay | BAMs | Results |
|---|---|---|
| AGILENT_GLOBAL_V2 panel | `/media/bdelolmo/Lexar/Exomes_UDMMP/AGILENT_GLOBAL_V2_BAMS/` (`originals/`, `AGILENT_GLOBAL_V2.bed`, `run_*.json`, `manifest_*.tsv`) | `.../AGILENT_GLOBAL_V2_BAMS/benchmarks/cnv/` and `.../benchmarks/sv/` |
| CREv4 exome | `/media/bdelolmo/Lexar/Exomes_UDMMP/BAMS/` | `/media/bdelolmo/Lexar/Exomes_UDMMP/CREV4_benchmarks/cnv/` |

The configs for these assays are in [`cnv/configs/`](cnv/configs) and
[`sv/configs/`](sv/configs). Any other panel or exome works with its own config.

The Lexar disk is exFAT: no symbolic or hard links. That is why CNV calls stay
inside their dataset and experiments refer to them by method name.

## CNV benchmark: datasets and experiments

A **dataset** is built once: the samples, the simulated CNVs (`truth.tsv`), the
BAMulator BAMs and the GRAPES2 calls. An **experiment** asks one question by
comparing GRAPES2 configurations ("methods") on one dataset. Experiments never
change a dataset, so earlier experiments stay valid and can be re-evaluated.

```
ROOT/                                   CREV4_benchmarks/cnv or AGILENT_GLOBAL_V2_BAMS/benchmarks/cnv
  INDEX.md                              start here: every dataset and experiment, with question and conclusion
  datasets/NAME/
    dataset.json                        how it was built: samples, events, design options, code
    samples.tsv  truth.tsv              the samples and the simulated CNVs
    raw/calls/METHOD/SAMPLE/            GRAPES2 on the original BAMs
    simulated/bams/SAMPLE/              BAMulator BAMs
    simulated/calls/METHOD/SAMPLE/      GRAPES2 on the simulated BAMs
    raw/ and simulated/ also hold grapes_work/ (depth shared by every method), logs/ and runs/
  experiments/DATE_QUESTION/            (GlobalV2: one subfolder per sequencing run)
    README.md                           question, dataset, methods, results table, conclusion
    methods.tsv  experiment.json        options, commit, code and runtime of each method
    report.html                         plots
    summary.tsv events.tsv calls.tsv samples_metrics.tsv single_exon_stages.tsv
```

A method name means one GRAPES2 configuration within a dataset. Its calls are
reused by name, and the benchmark stops if a name is reused with other options.
Pick a new name when the options change.

### Running an experiment

```bash
python3 benchmarks/cnv/cnv_benchmark.py run --config benchmarks/cnv/configs/crev4_no_offtarget.json \
  --dataset_dir ROOT/datasets/2026-12-07_standard \
  --output ROOT/experiments/2026-12-10_my_question \
  --question "Does option X help?" --baseline_method cohort_qual \
  --method current="" --method option_x="--my_option 1"

# after looking at the results, record the conclusion (also updates INDEX.md)
python3 benchmarks/cnv/cnv_benchmark.py report --output ROOT/experiments/2026-12-10_my_question \
  --conclusion "Option X: +1 point sensitivity, +0.5 false calls per sample; not adopted"
```

- `--baseline_method NAME` reuses the calls of NAME on the original BAMs, so
  only the simulated BAMs are called again (much faster). Use it when the new
  option should not change which loci are avoided by the design.
- A run that stops can be started again with the same command; finished steps
  are skipped.
- `dataset` builds a dataset only, `index` rewrites `INDEX.md`. All commands
  and options: [cnv/README.md](cnv/README.md).

### Rules

- **Frozen code.** Run benchmarks from a frozen copy of the repository, so that
  edits to the working tree do not change a run halfway. Each copy runs its own
  `grapes2.py` (`grapes2.py call ...`).
- **Refactors** must give identical tables on an existing experiment: re-run
  `report`, or `run` with the same methods, and compare `summary.tsv`,
  `events.tsv` and `calls.tsv`.
- **One question per experiment**, written with `--question` when it starts and
  `--conclusion` when it is decided. `INDEX.md` is how we find past results.

## Current results

PASS calls only. Sensitivity is the share of simulated CNVs found by a PASS
call. The default HMM uses the `standard` transition matrix (rows summing to 1;
it was called `scaled` in the experiments of 2026-12-09).

| Dataset | Segmentation | Sensitivity | False PASS calls per sample |
|---|---|---|---|
| GlobalV2 panel (3 runs, 132 samples, 1,799 CNVs) | default | 82.0% | 0.20 |
| | multiscale | 81.8% | 0.19 |
| CREv4 exomes (19 samples, 3,800 CNVs) | default | 71.2% | 5.3 |
| | multiscale | 71.5% | 5.0 |
| CREv4 exomes, large and low-mappability events (2,460 CNVs) | default | 81.2% | 12.1 |
| | multiscale | 81.5% | 11.1 |

### Decisions so far

| Experiment | Question | Decision |
|---|---|---|
| `2026-12-08_qual_posterior` (CREv4, GlobalV2) | multi-exon QUAL from P(any loss / any gain) instead of the posterior of the called state | **Adopted.** PASS sensitivity CREv4 68% → 71%, GlobalV2 80.2% → 81.7%; false PASS calls +0.5 (CREv4) and +0.02 (GlobalV2) per sample |
| `2026-12-08_exome_per_base` (CREv4) | per-base single-exon confirmation on exomes | **Not adopted.** False PASS calls 4.5 → 6.4 per sample: the single-exon random forest, trained on GlobalV2, does not transfer to exomes |
| `2026-12-09_segmentation` (CREv4, GlobalV2) | scaled transition matrix and multiscale HMM on the standard events | No clear winner. Scaled adds 0.7 false PASS calls per exome; multiscale finds more 1-10 Mb events on GlobalV2 (87% → 92%) |
| `2026-12-09_hmm_matrix_large_events` (CREv4) | legacy / scaled / conservative matrix, multiscale, `--min_hmm_mappability 50` on large and low-mappability events | Matrices barely differ; conservative loses 2-exon events (65% → 59%). Multiscale keeps large events in one piece (arm events split 42-46% → 4%). Mappability 50 finds more arm and low-mappability-edge events but splits edge events |

Follow-ups:

- **Transition matrix.** The legacy matrix (neutral row summing to 1.09) was
  removed because it is not a probability matrix. The row-normalized matrix is
  now `standard`. On exomes it costs about 0.7 false PASS calls per sample
  compared with legacy. A proper matrix with a neutral persistence between 0.908
  and 0.99 could recover that; not benchmarked yet.
- **Multiscale only to join large calls**, so that it does not add calls near
  chromosome ends on exomes.
- **Breakpoint interval for `--min_hmm_mappability`**, so that events ending in
  low-mappability targets are not split.
- Per-base single-exon confirmation helps panels (false single-exon calls 1.4 →
  0.4 per sample on GlobalV2) but not exomes, which do not get it by default.

## SV benchmark

One folder per run, `DATE_WHAT`, under `.../AGILENT_GLOBAL_V2_BAMS/benchmarks/sv/`:

```
2026-12-02_globalv2/
  report.html                           open this
  truth.tsv other_calls.tsv summary.tsv
  work/                                 simulated BAMs and caller outputs
```

Pass the same `--output` again to resume a run, `--evaluate_only` to evaluate
the existing calls again, or `--report_only` to rebuild the HTML. Event design
and options: [sv/README.md](sv/README.md).
