"""Render frozen assembly measurements and an example read layout as standalone artifacts."""

import argparse
import html
import json
import statistics
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from modules.utils import atomic_output_path, reverse_complement

SERIES = (
    ("baseline", "overlap", "Previous exact overlaps", "#727b86"),
    ("consensus", "overlap", "Prefix overlaps + consensus", "#137d79"),
    ("baseline", "fermi", "GRAPES fermi adapter (no EC)", "#d09132"),
    ("baseline", "fermi_ec", "fermi-lite + EC (raw unitigs)", "#8161a5"),
    ("before", "overlap", "Consensus before optimization", "#727b86"),
    ("optimized", "overlap", "Private-fragment interval votes", "#137d79"),
    ("optimized_mates", "overlap", "Final optimized overlap consensus", "#2569a3"),
    ("before", "fermi", "GRAPES fermi adapter (no EC)", "#d09132"),
    ("before", "fermi_ec", "fermi-lite + EC (raw unitigs)", "#8161a5"),
)
COUNTS = (500, 2000, 10000)
MAX_LAYOUT_READS = 100


def measured_series(rows):
    """Label each measured revision/assembler pair, including arbitrary source names.

    :param rows: Measurement records.
    :type rows: list[dict]
    :returns: Implementation, assembler, display label and color tuples.
    :rtype: list[tuple[str, str, str, str]]
    """
    defaults = {}
    for implementation, assembler, label, color in SERIES:
        defaults[(implementation, assembler)] = (label, color)
    seen = set()
    series = []
    for row in rows:
        key = row["implementation"], row["assembler"]
        if key in seen:
            continue
        seen.add(key)
        label, color = defaults.get(key, (f"{key[0]} {key[1]}", "#2569a3"))
        series.append((key[0], key[1], label, color))
    return series


def plot_timings(rows, output):
    """Plot median timings across scenarios, with timeouts marked as bounds.

    :param rows: Per-case measurements from results.json.
    :type rows: list[dict]
    :param output: Benchmark output directory.
    :type output: pathlib.Path
    :returns: None.
    :rtype: None
    """
    figure, axes = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
    for axis, error_rate in zip(axes, (0.0, 0.01)):
        for implementation, assembler, label, color in measured_series(rows):
            values = []
            for count in COUNTS:
                measurements = []
                for row in rows:
                    if row["implementation"] != implementation:
                        continue
                    if row["assembler"] != assembler:
                        continue
                    if row["reads"] != count:
                        continue
                    if row["error_rate"] != error_rate:
                        continue
                    if row["status"] == "OK":
                        measurements.append(row["median_ms"])
                if measurements:
                    values.append(statistics.median(measurements))
                else:
                    values.append(float("nan"))
                    axis.scatter([count], [20000], marker="^", color=color)
                    offset = 7
                    if assembler == "fermi_ec":
                        offset = -17
                    axis.annotate(">20 s", (count, 20000), xytext=(-35, offset),
                                  textcoords="offset points", color=color)
            axis.plot(COUNTS, values, marker="o", color=color, label=label)
        axis.set_xscale("log")
        axis.set_yscale("log")
        axis.set_xticks(COUNTS, ("500", "2,000", "10,000"))
        axis.set_xlabel("Input reads")
        axis.set_title(f"Substitution rate: {100 * error_rate:g}%")
        axis.grid(alpha=0.2)
    axes[0].set_ylabel("Assembly time (ms, log scale)")
    axes[1].legend(fontsize=8, loc="upper left")
    figure.suptitle("One thread; median across DELINS, DEL–INV, mixed alleles and repeat flank")
    figure.tight_layout()
    path = output / "timings.png"
    with atomic_output_path(path) as temporary_path:
        figure.savefig(temporary_path, format="png", dpi=160)
    plt.close(figure)


def plot_layout(output, rows):
    """Draw original read placements and base-vote coverage for a noisy DELINS case.

    :param output: Completed benchmark directory.
    :type output: pathlib.Path
    :param rows: Measurements used to locate a revision with layouts.
    :type rows: list[dict]
    :returns: True if a read-layout image was generated.
    :rtype: bool
    """
    prefix = None
    for row in rows:
        if row["case"] != "DELINS_500_0.01":
            continue
        if row["assembler"] != "overlap":
            continue
        candidate = output / f"work/simulated/calls/DELINS_500_0.01.{row['implementation']}.overlap.2"
        candidate_path = Path(f"{candidate}.layout.tsv")
        if candidate_path.is_file():
            prefix = candidate
            break
    if prefix is None:
        return False
    contigs_path = Path(f"{prefix}.contigs.tsv")
    layout_path = Path(f"{prefix}.layout.tsv")
    votes_path = Path(f"{prefix}.votes.tsv")
    with (
        open(contigs_path) as contigs_handle,
        open(layout_path) as layout_handle,
        open(votes_path) as votes_handle,
    ):
        first = contigs_handle.readline().rstrip().split("\t")
        contig = first[0]
        sequence = first[2]
        placements = []
        for line in layout_handle:
            fields = line.rstrip().split("\t")
            if fields[0] == contig:
                placements.append(fields)
        coverage = []
        for line in votes_handle:
            fields = line.rstrip().split("\t")
            if fields[0] != contig:
                continue
            total = 0
            for value in fields[2:6]:
                total += int(value)
            coverage.append(total)
    figure, axes = plt.subplots(2, 1, figsize=(12, 7), sharex=True,
                                gridspec_kw={"height_ratios": [1, 3]})
    axes[0].plot(range(len(coverage)), coverage, color="#137d79")
    axes[0].set_ylabel("Fragment votes")
    step = max(1, len(placements) // MAX_LAYOUT_READS)
    shown = 0
    for placement in placements[::step]:
        if shown >= MAX_LAYOUT_READS:
            break
        read = placement[1].rsplit(":", 1)[1]
        if placement[4] == "1":
            read = reverse_complement(read)
        start = int(placement[3])
        axes[1].plot((start, start + len(read)), (shown, shown),
                     color="#7ea7b8", linewidth=1)
        for offset, base in enumerate(read):
            position = start + offset
            if base != sequence[position]:
                axes[1].plot(position, shown, ".", color="#ca514e", markersize=3)
        shown += 1
    axes[1].set_xlabel("Contig position (zero-based)")
    axes[1].set_ylabel(f"Read placements (sample of {shown})")
    axes[1].invert_yaxis()
    axes[0].set_title("Noisy DELINS: original reads aligned to the voted consensus; red = substitution")
    figure.tight_layout()
    path = output / "layout.png"
    with atomic_output_path(path) as temporary_path:
        figure.savefig(temporary_path, format="png", dpi=160)
    plt.close(figure)
    return True


def table_rows(rows):
    """Escape measurement values and render their complete comparison table.

    :param rows: Measurements with independent quality metrics.
    :type rows: list[dict]
    :returns: HTML table rows.
    :rtype: str
    """
    rendered = []
    columns = ("case", "implementation", "assembler", "median_ms", "peak_rss_kib", "contigs",
               "longest_contig", "longest_exact_contig", "junctions_recovered", "junctions_total",
               "both_junctions_phased", "non_exact_contigs", "status")
    for row in rows:
        cells = []
        for column in columns:
            value = row.get(column)
            if value is None:
                value = "—"
            if isinstance(value, float):
                value = f"{value:.3f}"
            escaped = html.escape(str(value))
            cells.append(f"<td>{escaped}</td>")
        cells_text = "".join(cells)
        rendered.append(f"<tr>{cells_text}</tr>")
    result = "".join(rendered)
    return result


def main():
    """Write a standalone HTML report, timing plot and read-layout plot.

    :returns: None.
    :rtype: None
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    arguments = parser.parse_args()
    output = arguments.output
    results_path = output / "results.json"
    rows = json.loads(results_path.read_text())
    manifest_path = output / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    real_description = "No real BAM workload was requested."
    for row in rows:
        if row["case"] == "real_bam":
            bam_name = html.escape(Path(manifest["bam"]).name)
            region = html.escape(manifest["region"])
            real_description = f"The real workload contains {row['reads']:,} reads from {bam_name} at {region}."
            break
    plot_timings(rows, output)
    layout_image = ""
    if plot_layout(output, rows):
        layout_image = '<img src="layout.png" alt="Read layout and fragment coverage over a DELINS consensus">'
    validation = manifest.get("validation", {})
    test_description = html.escape(validation.get("tests", "Test results were not supplied for this run."))
    real_validation = html.escape(validation.get("real_comparison", "No full-caller comparison was supplied."))
    assembly_validation = html.escape(validation.get("assembly_comparison", ""))
    comparison_description = html.escape(manifest.get(
        "comparison_description",
        "Overlap revisions include their own consensus, read-layout and support work. "
        "Source hashes identify the revisions. The simulated matrix tests assembly "
        "behavior, not clinical sensitivity or false-positive rates."))
    profile_description = html.escape(manifest.get(
        "profile_description",
        "CPU profiles, when collected, are in work/profiles/. Instrumented CPU samples "
        "are development diagnostics; timing plots use uninstrumented frozen builds."))
    measurement_notes = html.escape(manifest.get("measurement_notes", ""))
    rendered_rows = table_rows(rows)
    document = f"""<!doctype html>
<html lang="en"><meta charset="utf-8"><title>GRAPES local assembly comparison</title>
<style>body{{font:15px system-ui;max-width:1250px;margin:32px auto;padding:0 20px;color:#243340}}
img{{max-width:100%}}table{{border-collapse:collapse;font-size:12px;white-space:nowrap}}
td,th{{padding:7px;border-bottom:1px solid #dfe5e8;text-align:right}}td:first-child{{text-align:left}}
th{{position:sticky;top:0;background:#edf3f4}}.scroll{{overflow:auto;max-height:700px}}
code{{background:#edf3f4;padding:2px 4px}}a{{color:#137d79}}</style>
<h1>GRAPES local assembly: prefix seeds, layout and consensus</h1>
<p>Frozen-source comparison on identical 150-base reads, one thread, median of three independent
processes. Synthetic inputs: DELINS, DEL–INV, equal reference/alternate mixture and repeat flank;
500, 2,000 and 10,000 reads, with no errors or 1% substitutions.
{real_description} The production recruitment cap is 500.</p>
<p>{measurement_notes}</p>
<p>Times include assembly and, for GRAPES adapters, support assignment and any layout work.
They exclude BAM recruitment, input/output and focal remapping. <code>fermi</code> is the current
GRAPES adapter without error correction. <code>fermi_ec</code> uses complete bundled fermi-lite
with error correction and reports raw unitigs, without GRAPES evidence filtering or support
assignment. It uses default graph thresholds; the GRAPES adapter retains weak branches.</p>
<p>{comparison_description}</p>
<img src="timings.png" alt="Assembly scaling with clean and noisy read sets">
<p>Timeouts are bounds at 20 seconds, not measured runtimes. Non-exact contigs can contain
sequencing errors or incorrect joins; they are not classified as false SV calls. Exact junction
recovery requires 30 correct flanking bases. DEL–INV phasing additionally requires the entire
truth sequence between both junction signatures in one contig. Real-input truth metrics are
unavailable and shown as dashes.</p>
{layout_image}
<h2>Measurements</h2><p><a href="summary.tsv">TSV</a> · <a href="results.json">Raw trials</a> ·
<a href="truth.json">Truth and input paths</a> · <a href="manifest.json">Source hashes and commands</a></p>
<div class="scroll"><table><thead><tr><th>Case</th><th>Revision</th><th>Assembler</th><th>ms</th>
<th>Peak KiB</th><th>Contigs</th><th>Longest</th><th>Longest exact</th><th>Junctions found</th>
<th>Junctions total</th><th>Both phased</th><th>Non-exact contigs</th><th>Status</th></tr></thead>
<tbody>{rendered_rows}</tbody></table></div>
<h2>Validation and CPU profiles</h2>
<p>{test_description} Checks include substitution-only bridges, both mismatch limits,
fragment/PCR vote deduplication, read orientations, branch preservation, length bounds,
DELINS and sparse DEL–INV assembly phasing. Full placements are revalidated after consensus.
Overlaps are ungapped; read insertion/deletion errors are not modeled.</p>
<p>{real_validation}</p>
<p>{assembly_validation}</p>
<p>{profile_description}</p>
</html>"""
    report_path = output / "report.html"
    with (
        atomic_output_path(report_path) as temporary_path,
        open(temporary_path, "w") as handle,
    ):
        handle.write(document)


if __name__ == "__main__":
    main()
