# SV (breakpoint) benchmark

## Focal remapping profiling

```bash
python3 -m benchmarks.sv.remap_benchmark \
  --before /path/to/frozen/before/src \
  --output /path/to/remapping_run --repeats 3 --cpu 3
```

Sources and both drivers are frozen before compilation. The kernel comparison
checks every score and piece coordinate on 12 DELINS, multi-jump, repeat and
negative workloads plus 500 randomized entry/exit cases. Complete focal remapping
then compares 12 assembled DEL, DELINS, DEL-INV, DUP, BND, orphan and reference
candidates, including both query orientations and insertions up to 350 bases.
This includes hypothesis search, reference-only score comparisons, homology,
normalization and the full anchor uniqueness check. Each number is the median
of three processes, with `--repeats` calls per process, excluding input parsing
and output writing. Reference fetching and candidate copying are included in
the complete-remapping measurement.

The December 9 frozen comparison is in
`/media/bdelolmo/Lexar/Exomes_UDMMP/AGILENT_GLOBAL_V2_BAMS/benchmarks/sv/2026-12-09_remapping/`.
Complete remapping of the 12-candidate matrix fell from 1,574 ms to 681 ms
(2.31x). Kernel and randomized-case outputs were byte-identical, as were the
complete candidate results. Full VCF, JSON and diagnostic products also matched
on the raw NA24385 and BAMulator-modified HG01110 exome windows at one and four
threads. These measurements cover remapping, not the complete SV caller.

The starting binary already failed two DEL-INV phasing tests because narrow
recruitment dropped bridging reads inside the inverted segment. A separate
recruitment fix retains the full assembly window for same-side breakends.
All 331 tests now pass, including singleton terminal overhangs and exact score
bounds checked against full alignment on 2,000 randomized inputs and long
insertions. Alignment equivalence is measured independently of this recruitment
fix by feeding identical assembled candidates to both frozen remappers.

## Local assembly profiling

```bash
python3 -m benchmarks.sv.assembly_benchmark \
  --source current=bin/grapes_sv/src --output /path/to/assembly_run \
  --repeats 1 --bam SAMPLE.bam --region chr17:78079070-78080270
```

Repeat `--source NAME=/path/to/caller/src` to compare revisions. The benchmark
freezes all sources, the bundled fermi-lite and its C++ driver before building;
`manifest.json` records source SHA256 values and compiler commands. Use a new
output directory for each run. All implementations receive identical TSV reads.
Inputs and calls follow the existing `work/raw/` and `work/simulated/` layout.

The simulated matrix includes DELINS, DEL-INV with two junctions, mixed
reference/alternate alleles and a tandem-repeat flank; each has 500, 2,000 or
10,000 reads, with no errors or 1% substitutions. Reads are 150 bases, sampled
in both orientations, with independent fragment identities. The production
default caps recruitment at 500 reads; larger sets test assembly scaling only.
An optional BAM region adds a real sequence workload. Its retained primary,
nonduplicate, MAPQ >=20 reads are all marked as evidence for this workload;
this does not measure candidate discovery or SV sensitivity.

Each time is the median of three independent single-thread processes, each
running `--repeats` assemblies. Timing excludes input loading and output writing;
peak RSS includes loaded reads and the assembler. Processes time out after
20 seconds; timeout rows have no inferred timing or quality result. Output
contigs are retained for independent evaluation. `summary.tsv`, `results.json`
and `truth.json` record raw measurements, exact 30-base-flanked junction recovery,
contig lengths and non-exact contigs. A non-exact contig may contain residual
sequencing errors or an incorrect join; it is not classified as a false SV call.

Three assembly modes are measured:

- `overlap`: the selected GRAPES revision, including fragment attribution and
  any layout/consensus work.
- `fermi`: GRAPES's current fermi-lite adapter, which builds and cleans the
  overlap graph without read error correction, then assigns evidence support.
  Identical adapter sources are timed once across revisions.
- `fermi_ec`: bundled fermi-lite's complete `fml_assemble` pipeline with error
  correction and its default graph thresholds. These are **raw unitigs** within
  the common length limits, without GRAPES evidence filtering, fragment
  attribution or the `maxContigs` ranking. It is measured once per input.

The December 9 comparison and frozen sources are in
`/media/bdelolmo/Lexar/Exomes_UDMMP/AGILENT_GLOBAL_V2_BAMS/benchmarks/sv/2026-12-09_assembly/`.
It includes `report.html`, `timings.png` and `layout.png`. Recreate the report with
`python3 -m benchmarks.sv.assembly_report --output /path/to/assembly_run`.

The subsequent speed comparison is in
`/media/bdelolmo/Lexar/Exomes_UDMMP/AGILENT_GLOBAL_V2_BAMS/benchmarks/sv/2026-12-09_assembly_speed/`.
Here `before` is the complete layout/consensus assembler before optimization;
`optimized` is the first interval-voting pass and `optimized_mates` is the final
version, including shared-fragment intervals and removal of unused read caches.
All three use the same calling rules and output features. This comparison
checks byte equality of contigs, read layouts and every base vote in all 25
workloads, in addition to measuring speed. `caller_equivalence.json` records
full-caller comparisons on raw exome and BAMulator-modified exome reads.
The final fixed-CPU comparison measured a median 2.15x improvement over all
25 workloads. The 3,677-read raw workload fell from 118.6 ms to 53.1 ms; the
GRAPES Fermi adapter took 716.9 ms and full fermi-lite with error correction
took 473.4 ms. All modes ran on CPU 3, one thread, with three independent
one-assembly processes per row. The workstation remains shared: wall times
vary with background activity, and isolated extreme ratios should not be
treated as guaranteed speedups. Earlier unpinned measurements are retained in
`unaffined_results.json`. These are assembly measurements, not end-to-end
caller timings. All
assembly products matched across 75 measured trials and 100 boundary mixtures;
full caller products also matched at one and four threads on both BAMs.

For CPU attribution, compile the driver and C/C++ sources with `-pg`, run in a
separate working directory, then inspect `gprof -b -p DRIVER gmon.out`. Sampling
percentages describe instrumented CPU samples, not end-to-end wall time.

Results of the AGILENT_GLOBAL_V2 run are in `/media/bdelolmo/Lexar/Exomes_UDMMP/AGILENT_GLOBAL_V2_BAMS/benchmarks/sv/`, one `DATE_WHAT` folder per run (see [../README.md](../README.md)).

## `sv_benchmark.py`

```bash
python3 benchmarks/sv/sv_benchmark.py --bed PANEL.bed --fasta REF.fa --output OUT SAMPLE.bam [SAMPLE.bam ...]
python3 benchmarks/sv/sv_benchmark.py --config benchmarks/sv/configs/globalv2.json --output OUT SAMPLE.bam [...]

# evaluate again the caller outputs in OUT/work (no new calls), then write the report
python3 benchmarks/sv/sv_benchmark.py --output OUT --evaluate_only

# write the HTML report again, from the tables of a finished run
python3 benchmarks/sv/sv_benchmark.py --output OUT --report_only
```

Any panel or exome works: `--bed`, `--fasta` and the BAMs (arguments or `--bam_dir`) can come from a JSON config (`--config`, keys = option names, relative paths relative to the file; `configs/globalv2.json` holds the AGILENT_GLOBAL_V2 settings). `--dataset` names the BAMs in the report. Simulated BAMs are reused when `OUT/work/simulated/bams/SAMPLE.done` exists.

- **Events:** 39 per sample: 15-90 bp deletions and duplications, 300 bp-20 kb deletions, duplications and inversions, and translocations. The larger ones have both cuts in targets (`both`) or only one (`one`).
- **`--event_set inversions`:** instead, 10 events per sample that are shorter than a read, so a contig crosses both junctions (the case of `--remapper chain`): inversions of 30, 45, 60, 90, 120 and 150 bp, and four inversions with deleted bases at both ends (`DEL_INV`: inverted piece and bases deleted before and after it, 45/20/30, 90/30/20, 60/100/50 and 120/50/100). Each is one BAMulator `delins` (the interval is replaced by the reverse complement of the inverted piece), with both outer cuts in targets. A short inversion is found by a passing INV call at its cuts. A `DEL_INV` is found when both junctions pass (`++` at the first cut and the end of the inverted piece, `--` at its start and the last cut): `PASS precise` if they are one event, `PASS precise, unlinked` if not; `one junction passes` is not found.
- **Heterozygous:** `HAPLOTYPE` is always `hap1`. With other values, `CLONAL_PROPORTION=1` changes every fragment for inversions, translocations and small variants.
- **Small events** use BAMulator's small-variant mode. The second copy of a duplication is inserted after the first one, as only reads over the insertion point are changed.
- **Targets:** only those near the events are called, unless `--full_panel` is used. The cuts are chosen where there is depth, so the sensitivity is higher than for random events.
- **Regions:** as in the pipeline, the ENCODE blacklist and the GIAB mask of `--genome_version` (hg19 by default, or hg38) are passed to the caller. `truth.tsv` and `other_calls.tsv` show which calls are `MASKED`.

Outputs in `OUT/`: `report.html`, `samples.tsv` (samples, runs and original BAMs), `truth.tsv` (each event, its result, the calls that found it and their support, VAF and breakpoint distances), `other_calls.tsv` (passing calls that were not simulated) and `summary.tsv`. `OUT/work/` holds the rest: `raw/` (grapes_sv2 on the original BAMs), `simulated/bams/` (BAMs with the SVs inserted, with BAMulator configs and logs), `simulated/calls/` (grapes_sv2 on them) and `bamulator/` (its scratch files).

The report (`sv_report.py`, charts from `../report_kit.py`) has two tabs. **Overview**: the samples, the simulated variants (how they were made, counts by type, size and breakpoints in targets, the full list), then the results: sensitivity, precision and F1 by type, detection by size (area charts), outcome of each event, altered fraction, support, evidence, breakpoint accuracy, genotypes, MASKED, missed events and false calls. **Calls (VCF)**: every VCF record of each simulated BAM under its VCF field names, with its outcome (TP, FP, Pre-existing or Filtered) and the simulated event it found.
