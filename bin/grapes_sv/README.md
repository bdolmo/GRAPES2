# GRAPES-SV2

The `--breakpoint` workflow uses `grapes_sv2`, a C++17 / HTSlib caller. It
includes the same `bin/TargetDepth/src/BamReader.h` as TargetDepth. SeqLib,
BWA, Boost and the legacy `GRAPES` executable are not dependencies of SV2; only
the fermi-lite sources included with SeqLib are compiled.
The legacy caller is in `old/`, only for comparison.

## Build and run

Use GCC 9 or later, OpenMP, make, pkg-config and HTSlib >= 1.17. The default
build reuses TargetDepth's private HTSlib 1.25 prefix when it exists; otherwise
it uses the installed HTSlib. It links statically by default.

```bash
# From the repository root, if a modern HTSlib is not installed:
GRAPES_HTSLIB_ONLY=1 bash bin/TargetDepth/build_htslib.sh
make -C bin/grapes_sv -j4
bin/grapes_sv/grapes_sv2 --version

# Or select a different HTSlib / dynamic linkage:
make -C bin/grapes_sv HTSLIB_PREFIX=/opt/htslib LDFLAGS=

# Standalone run; prefix may include a new directory:
bin/grapes_sv/grapes_sv2 \
  --bam sample.bam --reference reference.fa --bed targets.bed \
  --sample sample --output-prefix results/sample.GRAPES2.breakpoints \
  --threads 4
```

BAM/CRAM and reference FASTA must be indexed. BAM header chromosome names and
lengths must agree with the reference. `--bed` is optional for the standalone
caller; omitting it scans all chromosomes. GRAPES2 supplies its target BED.
Run `--help` for all thresholds. GRAPES2 exposes the main thresholds through
`--sv_min_support`, `--sv_min_mapq`, `--sv_min_clip`, `--sv_min_size`,
`--sv_max_size`, `--sv_assembler`, `--sv_remapper`, `--sv_assembly_window`,
`--sv_max_reads`, and `--sv_max_fragment`; its normal `--threads` controls
candidate workers.

The Docker native builder builds this executable from source using the same
pinned, checksum-verified HTSlib release. To check only that stage:

```bash
docker build --target native-builder -t grapes2-sv2-buildcheck -f docker/dockerfile .
```

## Source files (`src`)

| Files | What they do |
| --- | --- |
| `Main`, `Options`, `Config` | Program, command line and settings |
| `Types` | Data passed between stages |
| `BamRecord`, `Cigar`, `Sequence`, `Reference`, `Intervals` | Reading and basic operations |
| `Scan`, `ReadEvidence`, `FragmentSize` | Evidence from the BAM |
| `Cluster` | Group the evidence into candidates |
| `Call` | Steps for one candidate, which use the files below |
| `Recruit` | Reads to assemble |
| `Assembly`, `AssemblyFermi`, `AssemblyOverlap` | Contigs |
| `Align`, `JumpAlign`, `Remap` | Find the junction in a contig |
| `Chain` | Pieces of a contig, for `--remapper chain` (experimental) |
| `Haplotypes`, `ReadAlign` | Align each read to the variant and the reference |
| `Support`, `Filters`, `Genotype` | Count fragments, filter and genotype |
| `Collapse`, `Templates`, `Events`, `Phasing` | Merge equal junctions, join template insertions, link inversions |
| `Output`, `VcfHeader`, `VcfRecord`, `Tables`, `TextFormat` | Results |

## Calling stages

1. Merge and pad target intervals, then extract terminal soft clips, SA
   adjacencies, discordant pairs, and CIGAR insertions/deletions. Ignore unmapped,
   duplicate, QC-failed and secondary alignments for discovery. Supplementary
   records can contribute clipping/indel sequences; primary records supply SA
   and pair adjacency hypotheses. Parse hard clips and reverse-strand query
   coordinates before interpreting SA adjacency. Require clip length and mean
   clipped base quality. Exclude either cut falling inside the blacklist
   (`--blacklist`, the ENCODE consensus blacklist in the pipeline). BED files
   can be plain or gzipped.
2. Estimate fragment length from up to 100,000 inspected records using proper
   first-mate observations. With at least 30 observations, the FR threshold is
   median + max(20, 6 x 1.4826 x MAD); otherwise it is 1,000 bp.
   `--max-fragment` overrides the estimate. FR excess span implies DEL, RF
   implies tandem DUP, FF/RR imply an inversion junction, and interchromosomal
   pairs imply BND. A zero TLEN falls back to the mapped fragment span.
   Pairs whose mates overlap are ignored: they are fragments shorter than the
   reads. **Pairs slightly too long are not evidence of a deletion.** In targeted
   sequencing the depth is high, and the tail of normal fragments looks like a
   deletion. Split reads, soft clips, CIGAR deletions, and pairs at least twice
   the limit are the evidence. The shorter pairs can show where to look for soft
   clips, but they count neither in `SUPPORT` (nor `PE`) nor in the genotype,
   and groups with nothing else are left out.
   The minimum size (`--min-size`, 15) is the same for every type.
   Pairs do count for duplications, inversions and translocations.
3. Cluster linked evidence using both coordinates and retained sides. Precise
   evidence seeds precede pairs and unlinked clips. Fixed seed bounds prevent
   chaining nearby junctions into one large cluster. A pair joins a split read
   or indel seed only if it fits its cuts (see step 7). Count `(RG, QNAME)` once
   per fragment, independently of mate, supplementary record and evidence type.
   A cluster becomes a candidate only with `--min-support` different fragments
   (3 by default). For a cluster that links both cuts, only the fragments that
   link them count (split reads, pairs, indels): the unlinked clips near it are
   given to it, but they may belong to another junction. A cluster of unlinked
   clips needs as many clips **at one position**: clipped on the same side
   within 5 bases of each other, as the split reads of a junction, and with a
   mean quality of 20 or more in the clipped bases. Clips spread over the
   cluster window, or of low-quality read ends, are not a junction: on an
   exome (NA24143) these clusters were a third of the candidates, all
   rejected after assembly (mostly `LocalReference`, the contig was the
   reference), and leaving them out cut the CPU time by a fifth with the
   same calls. Weak deletion pairs never count. Smaller clusters
   are noise and are not written. The clips of a linked cluster that is too
   small are clustered again alone, as for a junction without split reads.
   Supplementary records are not used: the primary record holds the whole read,
   and its SA tag shows the split.
4. Recruit sequences around both breakends, including all evidence categories
   and nearby reads. Each worker thread opens the BAM once and reuses it for
   all its candidates, with a 32 MB cache of decompressed BAM blocks. The
   candidates are sorted by position and each thread takes eight consecutive
   ones at a time, so nearby candidates read cached blocks instead of reading
   and decompressing them again. The whole assembly window (500 bp) is read, so the
   mates of the evidence are always seen, but when both breakends are known,
   aligned reads without evidence are recruited only within one read length
   of a breakpoint: reads further away add reference sequence only. Unmapped
   reads, candidates without a known partner and inversion-like candidates
   keep the whole window. Retain evidence
   sequences first, then select nearby sequences deterministically (by a hash
   of each read, computed once per read). Bound local
   recruitment, assembly reads, contigs and contig length. Mark downsampled
   candidates explicitly. Every candidate is assembled, whatever its kind of
   evidence, except one without a split read, an indel read, a pair whose
   mate maps well, or `--min-support` clips at one position (as a cluster of
   clips alone, step 3). That is, pairs whose mates map poorly (seen in the
   BAM below `--min-mapq`) and, at most, scattered clips: no read of it could
   count as support, so it is dropped before assembly and only counted
   (`poor_mate_candidates` in metrics.json). This
   happens in BAMs without `MQ` tags, where the scan cannot see the mate's
   quality, typically with mates in a repeat that attracts pairs from many
   places. The scan cannot see those mates either: they are usually off the
   targets, where it does not read. On an exome (NA24143) these candidates
   were 323 of the 543 left after clustering, all of them failed to
   assemble, and dropping them cut the CPU time by a third with the same
   calls. A mobile element insertion keeps its candidate: its pairs have
   mates in the repeat, but its clips pile up at the insertion point.
   The final support threshold is applied after remapping and
   duplicate collapse.
5. Assemble the reads (`--assembler`, or `--sv_assembler` in GRAPES2):
   - `fermi` (default): fermi-lite string graph, compiled from
     `bin/SeqLib/fermi-lite`. Reads are not error-corrected, and branches with
     few reads are kept, because its default cleaning counts identical reads as
     one and removes SVs with few reads. Contigs without a read of the SV
     evidence are then dropped.
   - `overlap` (secondary): a SSAKE-style prefix k-mer assembler with a read
     layout and fragment-level base consensus. On an exome (NA24143) its
     assembly step took about a tenth of fermi-lite's CPU time, but assembly is
     under a fifth of the run, and its contigs cost more in remapping and
     memory, so fermi-lite stays the default. As with fermi-lite, only contigs
     holding a read of the SV evidence are kept; reads without evidence can
     still seed a contig, because the alternative allele at a branch may be
     reached only from reads past the breakpoint. Compact disjoint prefix seeds retrieve
     candidate overlaps in both orientations; the whole overlap must pass
     **both** mismatch limits. At the defaults, 25 bases allow no substitutions,
     40 bases allow one, and 150 bases allow three. Cached reverse complements
     and base codes, sequence deduplication and indexed placement avoid repeated
     sequence conversion and all-against-all read searches. Extension votes use
     each fragment once per position, including overlapping mates. A supported
     competing base stops extension; separate seeds can retain the alternative
     branch. Supported ties and non-majority base choices also stop extension.
     Correctable seeds already explained by a contig do not rebuild it.
     Final support comes from revalidated full-read placements against the
     consensus. Equally good repeat placements are excluded; unsupported ends
     are trimmed. When duplicate candidates merge, read layouts are deduplicated,
     reflected if the contigs have opposite orientations, and their fragment
     votes are rebuilt. The seed-attempt budget and output count are bounded by
     `--max-contigs`. Overlaps tolerate substitutions, with no gaps in the read
     alignment. DELINS and DEL-INV haplotypes can still assemble because reads
     across their novel junctions overlap in the alternate sequence.
     K-mer searches roll the encoded seed forward one base at a time. Overlap
     verification compares 16 bases together on SSE2 systems, with a scalar
     fallback elsewhere. Private-fragment votes use interval coverage plus
     substitution corrections. Shared fragments contribute only intervals
     not already covered by an earlier mate. Extension only counts the
     terminal voting window. A cache
     of terminal sequences reuses identical extension decisions, with at most
     1 MiB of cached sequence/stop text per candidate. Identical finalized
     sequences reuse their earlier recruitment. These paths preserve all
     read limits, mismatch rules, branch decisions, layouts and base counts.
   Neither shares state between workers.

   Overlap-only controls (native CLI uses the names below; GRAPES2 prefixes them
   with `sv_`, for example `--sv_assembly_max_mismatches`):

   | Option | Default | Meaning |
   | --- | --- | --- |
   | `--assembly_max_mismatches` | 3 | Absolute substitutions allowed in an overlap; 0 requires exact matches |
   | `--assembly_max_mismatch_rate` | 0.03 | Maximum substitutions divided by overlap length; also checked for final placements |
   | `--assembly_min_base_support` | 1 | Independent fragments required per added base; use 2 or more for stricter extension |
   | `--assembly_branch_fraction` | 0.25 | Competing base fraction that stops extension, when it also meets the base-support threshold |

   One-fragment extension preserves sparse bridges between complex-event
   junctions. The caller still applies `--min-support` after focal remapping.
   Votes are unweighted by base quality. Where overlapping mates disagree, the
   first placement in deterministic node order supplies that fragment's vote.
   At the default support threshold of one, an edge read contributes its entire
   unbranched overhang after a valid full-overlap check. Its terminal bases do
   not need a second overlapping read. Higher support thresholds also apply to
   these tails. Linked inversion-like candidates retain interior reads across
   the assembly window so separate junction read groups can phase through one
   contig; ordinary linked candidates keep the narrower recruitment interval.
6. Align each contig, in both orientations, to the reference windows of both
   breakends at once, with a jump between them (`JumpAlign`). A match scores 2, a
   mismatch -8, a gap -12 and -1 for each extra base, a jump -5, and inserted
   bases at the jump -12 in total. So an error or SNP next to the junction is a
   mismatch, and not an insertion. The anchors need at least 30 bases (bases of
   a microhomology count for both) and 75% of their perfect score. The jump must
   improve on an alignment without it. **Local uniqueness check**, as in
   Manta: the left and right contig segments flanking the breakpoint are
   aligned again to the reference within the assembly window (500 bp) around
   both breakpoints, on both strands. If either aligns equally well (same
   score) to another place, the candidate gets `AmbiguousAlignment` and is
   filtered out: it is written to `candidates.tsv` only, not to the VCF. A
   place shifted within the microhomology counts as the same place.
   Rejected candidates keep named filters.
   If a read has another junction next to this one, a third window is also
   tried, with two jumps. It resolves contigs with a short piece (20 bases or
   more) between both junctions.
   **Chain remapping** (`--remapper chain`, or `--sv_remapper chain` in
   GRAPES2; experimental, off by default) also finds both junctions of a contig
   when no read shows where they are. It follows the interval chaining of
   SViCT, kept focal: the contig is compared only with the windows of the
   candidate, never with the whole genome. The 14-mers of the contig are looked
   up in both strands of the windows; consecutive k-mers on one diagonal are an
   interval (a mismatch does not split it). The intervals are the vertices of a
   directed acyclic graph in contig order, and the heaviest path (bases matched,
   -10 for each jump to another place or strand; diagonals up to 8 bases apart
   are one piece with a small indel) is the chain. When the chain has two
   junctions or more, each piece gets a window (the piece and 50 bases on each
   side, in its strand), and `JumpAlign` aligns the whole contig through them,
   with one jump per junction. The candidate is the junction of the chain at
   its breakpoints. The score is that of the whole contig, so it is compared
   with the other alignments on equal terms: a short piece between two
   junctions counts as aligned bases, not as bases inserted at a flat cost.
   Candidates found this way have `assembly_status` `REMAPPED_CHAIN`; the VCF header has
   `##grapes_sv_remapper=chain`, and `metrics.json` counts them
   (`chain_bridges`, `chain_passing_junctions`).
   Chain remapping adds to jump remapping; it does not replace it. For each
   candidate:
   1. The candidate's windows are tried first, as without chaining.
   2. Every contig is chained.
   3. A chain alignment is tried only when the chain has three pieces or more
      and one of its junctions is at the candidate's breakpoints.
   4. The best score wins, and a tie keeps the first alignment.

   A contig across one breakpoint of a deletion, duplication, inversion or
   translocation chains into two pieces, so these candidates are called exactly
   as without chaining; the only extra cost is the chaining, about 1% CPU. On
   the BAMulator benchmark of six exomes, the 234 simple SVs gave identical
   calls in both modes. On 24 short inversions with deleted bases at both ends
   (`DEL_INV`), both junctions passed in 22 with chaining and in 19 without.
   There were no new false calls.
   Jump alignment excludes reference columns before the earliest allowed entry
   and beyond the latest allowed exit. Once a bridge passes validation, later
   orientations and traversals use an exact score-only test before reconstructing
   coordinates. A path is discarded only when its best possible completion cannot
   beat that bridge; equal scores retain the earlier result. Perfect-match score
   bounds can reject an orientation immediately. Reference-only comparison scores
   also use integer rows without coordinate tracking. Anchor uniqueness continues
   to search the full focal windows and both orientations.
   **Anchor seeds:** with `--min-anchor` 30 or more, an anchor that can pass
   always has an exact match of 13 bases (each mismatch needs 19 matches to
   keep 75% of the perfect score, so 30 bases or more always hold an exact run
   of 13). A query without a 13-mer of the first or of the last window is
   skipped once a bridge is found or the contig looks like the reference.
   Before that it is still aligned, because a failed alignment can mark the
   contig as reference-like. Results do not change; on an exome this halves
   the remapping time, most of which goes to candidates without a bridge.
   When passing candidates have a common cut and most of their fragments, only
   the one with most links (split reads, pairs, indels) passes. The others get
   `SharedReads`. If others have as many links, the one that is kept has
   `AMBIGUOUS` in INFO, and its partner position is not certain.
   Then each read counts for one call only: the passing calls take their reads
   best first (most links, then most reads), and a read taken by a call does
   not count for the others. A read stays in two calls only if it is a split
   read of both (it crosses both junctions itself) or if they are one `EVENT`.
   A call left with fewer than `--min-support` reads gets `LowSupport`, and the
   genotype of the others is computed again with the reads they keep.
7. Infer inserted sequence and reference microhomology, normalize equivalent
   cuts to the leftmost first breakend, and collapse independently assembled
   identical junctions. Recount supporting fragments by category.
   With a resolved junction, every read with sequence evidence (split reads,
   soft clips, reads with an indel) is aligned whole to two haplotypes built
   from the breakends (`Haplotypes`): the variant (the reference pieces kept by
   both breakends, 300 bases each, joined with the inserted bases) and the
   reference around each cut. The alignment is glocal (`ReadAlign`): the read
   is aligned from end to end, anywhere in the haplotype, and an end of the read
   can stay unaligned for a cost of 10 (as a clip; a read that crosses another
   junction, or an adapter). Match 2, mismatch -8, N 0, gap -12 and -1 for each
   extra base. A read supports a haplotype if its alignment there
   - has at least 50 aligned bases,
   - has at most 5% mismatches (at least 2 are allowed),
   - has at most 2 gaps, with at most 10 bases in total (a germline indel
     near the junction takes one),
   - covers the junction with 16 bases on each side (plus the microhomology),
   - and scores strictly better than on the reference.
   In an inversion, the piece that turns around stops at the other cut, where
   the other junction is.
   Split reads and reads with an indel must also have both positions near the
   cuts. Without a resolved junction (pair-only calls), they count by position
   only. A pair supports a resolved
   junction only if each read lies on the side of its cut that its strand
   implies (a forward read ends before its cut, a reverse read starts after it,
   10 bases of tolerance) and the two reads are at most one fragment
   (`--max-fragment`) away from the cuts in total. For a tandem duplication both
   mates are then inside it. For a pair-only call the cuts are not known, so each
   read may be up to one fragment from its cut. Discordant support requires mate
   quality from an MQ tag or observed primary mates. An observed poor-quality
   mate overrides an optimistic MQ tag.
8. Recount reference fragments at each cut, excluding alternate fragments. With a
   resolved junction, each read that crosses the cut (with its soft clips) is
   aligned to the variant and to the reference with the same rules: it counts
   for the one it fits better, or for none. A read that fits both equally well
   counts as reference: around a tandem duplication longer than a read minus 32
   bases, no read can tell them apart. A read that fits the variant better,
   although the aligner did not split or clip it (a small variant aligned
   through with mismatches), counts for the genotype (`AD`, `AF`) but **not** as
   support: a call needs `--min-support` fragments that the aligner itself
   shows as split, clipped, indel or discordant reads. Without a resolved
   junction, a read counts as reference if its alignment in the BAM crosses the
   cut in a contiguous block with at least 16 bases on each side.
   When discordant pairs count in the support, normal pairs that span the cut
   (forward read before it, reverse mate after it, at most one fragment long)
   count as reference too, so that both sides count the same kind of fragments;
   otherwise the altered fraction of large events is too high. Candidates of the
   same junction are merged first and the reference is counted again with all
   their fragments.
   A candidate that is already rejected (`LocalReference`,
   `AmbiguousAlignment`, `AssemblyFailed`, `Unresolved` or `LowSupport`) is
   not counted or genotyped: none of these filters can be removed by the
   reference count. On an exome this is about nine candidates in ten, and it
   saves a second BAM query at each of their breakpoints. If such a
   candidate is merged later with another one of the same junction, the
   reference of the merged candidate is counted as above.
   Use the smaller breakend reference count, but not from a cut with less than a
   quarter of the depth of the other one: it is outside the targets, so it has no
   reference reads to count and the call would look homozygous. The
   expected fraction of a heterozygous call is then 0.25, as its fragments are
   captured by one side only. Calculate a diploid breakpoint
   genotype from binomial allele fractions 0.01, 0.5 and 0.99 and output
   `GT:GQ:DP:AD:PL`. Pair-only calls remain `IMPRECISE`; fewer than the configured
   support count of reference fragments leaves their genotype missing. Pair-only
   genotypes do not assign a CNV copy number.

## Low-fraction variants

The genotypes are germline (0, 50 or 100%), so a variant in few cells looks like
0/0 and gets `HomRef`. With `--min-vaf` (`--sv_min_vaf` in GRAPES2) it passes from
that fraction, if it is above the 1% error rate. It gets `GT=0/1`, `GQ=0`, and a
`QUAL` against errors. `FORMAT/AF` gives the fraction.

## Small tandem duplications

Aligners write a small tandem duplication as an insertion in the CIGAR, or as
soft clips. In both cases the contig can be explained with a jump from the end of
the duplicated piece back to its start, so it is reported as `DUP` and not as
`INS`. Reads with the insertion count as support if they cross that junction.
Checked with simulated FLT3-ITD of 10 to 180 bases.

## Inversions

An inversion has two junctions: one joins the cuts with sides `++`, the other
one with sides `--`. Each one is first called alone, as a breakend (BND). Two of
them are one event (`Events`) if the same reads or the same contig show both
(`phase_method` READ or ASSEMBLY in `candidates.tsv`), or, as in other callers,
if both pass and their cuts are at most 20 bases apart at each end (POSITION).

- A simple inversion (at most 20 deleted bases at each end) is written as one
  line, `SVTYPE=INV` with `<INV>`, from the first cut to the second one, as
  GATK-SV and Sniffles do. `CIPOS` and `CIEND` cover the cuts of both junctions.
  Its support adds the reads of both junctions, and its reference reads are
  counted at both cuts, so that the fraction of a heterozygous inversion is 0.5.
- An inversion with longer deletions at its ends stays as two breakend lines,
  with the same `EVENT`, `CPX_TYPE=DEL_INV` and `CPX_INTERVALS`. Position alone
  does not link them.
- A junction without its partner (for example, the other one is outside the
  targets) stays as a breakend line: one junction does not prove an inversion.
- An inversion shorter than about a read (under ~100 bases with 120-base reads)
  gives a contig that crosses both junctions. With the default remapper it is
  found as a deletion whose inserted bases are the inverted piece (`template`
  on the minus strand), and often fails support. `--remapper chain` aligns the
  contig through both junctions and calls the inversion (or `DEL_INV`).

## Template insertions

A short piece of the reference (up to 1 kb) can be copied into a junction. The
reads then have two junctions, which alone look like a duplication and a
deletion that do not exist. They are replaced with one event when:

- a contig goes through the first side, the piece and the second side, and
- the piece is not inside the deleted interval. There it is not a copy, and the
  event is two deletions, or an inversion with deletions.

The `template` column of `candidates.tsv` gives the origin of the inserted bases as `chrom:start-end:strand`
(zero-based, half-open). It is also given for shorter insertions, from 20 bases,
that fit in only one place of the windows. A deletion with inserted bases is
`<DEL:INS>`. It is written to the BED, as a deletion, only if the inserted bases
are less than 10% of the deleted ones.

## Output contract

All paths below start with the supplied output prefix. The Python workflow
uses `<output_dir>/<sample>/<sample>.GRAPES2.breakpoints`.

| Suffix | Contents |
| --- | --- |
| `.vcf` | Sorted VCF 4.3: passing calls and calls with an informative filter, with reciprocal BND records |
| `.bed` | PASS-only intrachromosomal projection for the existing CNV merger |
| `.evidence.tsv` | Every candidate's raw evidence, read name, RG, coordinates, flags, MAPQ, mean base quality, clip length and accepted-support status |
| `.candidates.tsv` | Candidate seed and refined cuts, type, precision, raw/accepted fragment counts, assembly outcome, filters, and the details that are not in the VCF (phasing, template, clips by side, assembly counts, junction entropy, GC and homopolymer) |
| `.contigs.fa` | Local contigs linked to event IDs, with contributor fragment counts |
| `.assembly_layout.tsv` | Overlap assembler: original read keys and fragment IDs, zero-based half-open contig intervals, strand relative to the original input sequence and substitution counts |
| `.assembly_consensus.tsv` | Overlap assembler: A/C/G/T fragment votes per position, coverage, consensus fraction and left/right extension stopping reasons |
| `.metrics.json` | Scan, library, candidate and call counts plus principal thresholds |
| `.console.log` | Python workflow's native caller log |
| `.manifest.json` | Python workflow's input/configuration identity and output SHA256 digests |

VCF positions are one-based; BED and TSV cuts are zero-based interbase
coordinates. A retained side `+` keeps the sequence left of a cut; `-` keeps the
sequence right of it. A BND junction is one line, as in Delly: it is at the
first cut, its ALT (breakend notation) points to the second cut, and `CHR2` and
`POS2` give the second cut too; there is no mate line (no `MATEID`). `CIPOS`
is for the first cut, `CIEND` for the second, and `STRANDS` and `EVENT` identify
the junction. A reciprocal translocation is two lines, one for each junction.
`SVLEN` is negative for deletions. The VCF is sorted in BAM header contig order.

The VCF uses the field names of the VCF specification and of common callers
where one exists: `SVTYPE`, `END`, `SVLEN`, `CIPOS`, `CIEND`, `IMPRECISE`,
`HOMLEN`, `HOMSEQ`, `EVENT` (VCF), `SVINSSEQ` and `SVINSLEN` (Manta), `CHR2` and `POS2` (Delly),
`SR` and `PE` (Delly, Lumpy), `STRANDS` (Lumpy), `SUPPORT` (Sniffles), `MAPQ`
(Delly), `MBQ` (Mutect2), `CPX_TYPE` and `CPX_INTERVALS` (GATK-SV), and
`GT:GQ:DP:AD:AF:PL` per sample, with `AF` the fraction of fragments with the
variant (Mutect2). The other INFO fields are `SC` (soft-clipped reads), `INDEL`
(reads with the variant as an indel in their alignment), `MASKED` and
`AMBIGUOUS`. Diagnostics that no common caller reports are in `candidates.tsv`.

`SUPPORT` counts the alternate fragments that the aligner shows as evidence.
`SR`, `SC`, `PE` and `INDEL` split it: each fragment counts once, in its
strongest kind (split read, then indel, then soft clip, then discordant pair),
so `SR + SC + PE + INDEL = SUPPORT`. A split read whose mate is discordant is
`SR` only. The alternate count of `AD` also includes the reads that fit the
variant when aligned again, so it can be higher than `SUPPORT`. In INFO,
`SVTYPE`, `SVLEN` and `END` come first. All read names remain in the evidence table rather than
creating huge VCF INFO fields. Unassembled pair calls do not have `HOMSEQ` or
`SVINSSEQ`.
`CIPOS`/`CIEND` describe equivalent homology cuts for refined events, or observed
pair bounds expanded by the fragment threshold for pair-only events.

Calls with a cut inside the mask (`--mask`) get the INFO flag `MASKED`. The
pipeline uses the GIAB v3.3 "all difficult regions" (tandem repeats, low
mappability, segmental duplications, extreme GC): calls there are less reliable,
but real variants happen there too, so it is a warning and not a filter. It
covers 21% of the bases of a typical panel. Unlike the blacklist, it does not
remove any evidence. Both exist for hg19 and hg38, with `chr` names. The log
gives the number of intervals loaded, and warns if none is on a chromosome of
the BAM (another genome version, or `1` instead of `chr1`).

Only filters that say something useful about a resolved junction reach the VCF:
`Blacklist`, `LowComplexity` and `LowQual` (quality below 10). `LowComplexity` marks
low-entropy sequence at the junction, and also a deletion or duplication that
lies inside a tandem repeat: when the homology at the junction (`HOMLEN`) is at
least as long as the event, the junction can slide along the whole repeat, and
the call is a change in the length of a repeat (for example 16 T removed from a
run of 29 T). A candidate with any other
filter means there is no variant to report, and it is written to `candidates.tsv`
only: fewer fragments than `--min-support` (`LowSupport`), failed assembly
(`AssemblyFailed`), a clip without partner (`Unresolved`), a contig that is the
reference (`LocalReference`), a reference genotype (`HomRef`), reads that another
candidate explains better (`SharedReads`), size limits (`Size`) and a contig
segment that aligns equally well to another place nearby (`AmbiguousAlignment`,
the local uniqueness check above). Pairs are not
required: `PE` gives their number, and it can be 0 in a passing call. Only PASS interval
calls reach the legacy BED path. The native VCF preserves BNDs, filters,
genotypes and detailed evidence for subsequent CNV/SV reconciliation. That
reconciliation still needs a policy for matching events, resolving CN/genotype
conflicts and retaining BND records in the final GRAPES VCF.

The workflow stages a complete output bundle, validates the VCF sample and
record count, replaces outputs, then publishes the manifest last. Failed runs
raise an error and retain the prior outputs. Reuse requires matching input
paths, sizes and modification times, indexes, binary, thresholds, thread count
and all output digests. `--force` recomputes the bundle. This is not a cache for
inputs whose contents change while preserving both size and modification time.

## Validation and current limits

```bash
python3 -m pytest -q test/test_breakpoint.py
```

Synthetic indexed BAM/CRAM fixtures exercise DEL/DUP/INV/INS/BND coordinates,
hard-clipped SA and reverse primary alignments, read extension, microhomology,
local repeat rejection, softclip-only calls, fragment deduplication, pair rules,
mate quality, missing genotypes, blacklist/target handling, reproducible OpenMP
output, malformed SA entries, missing indexes and cache failure/recovery.

Real-cohort sensitivity and precision have not yet been measured. GQ and QUAL
are uncalibrated diploid breakpoint likelihoods, not Manta-equivalent scores or
a somatic model. A single inversion junction is written as breakends: it does not
prove both boundaries of a balanced inversion. Large pure insertions without a bridging
contig remain unresolved, as do remote softclip-only events without a linked
SA/pair hypothesis. Unlinked clips search their focal assembly window only.
There is no genome-wide contig mapping or exhaustive retrieval of unplaced
unmapped mates. Discovery evidence is held in memory; whole-genome scaling has
not been benchmarked. Increasing resource limits may improve assembly at the
cost of worker memory and runtime.
