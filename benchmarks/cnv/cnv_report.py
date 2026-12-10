"""HTML report of the CNV benchmark.

One self-contained page, written from the tables of cnv_benchmark.py
(events.tsv, calls.tsv, samples_metrics.tsv, summary.tsv, truth.tsv,
samples.tsv and single_exon_stages.tsv). Charts and page come from
benchmarks/report_kit.py, shared with the SV benchmark.
"""

import datetime
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import report_kit as kit  # noqa: E402
from report_kit import escape, percent  # noqa: E402

SIZE_CLASSES = ["1 exon", "2 exons", "3-5 exons", "6-10 exons", "whole gene", "large 1-10 Mb",
                "11-50 targets", "51-100 targets", "arm 10-50 Mb", "low mappability edge"]
SIZE_LABELS = {"1 exon": "1 exon", "2 exons": "2 exons", "3-5 exons": "3-5", "6-10 exons": "6-10",
               "whole gene": "gene", "large 1-10 Mb": "1-10 Mb"}
TYPES = ["DEL", "DUP"]
TYPE_NAMES = {"DEL": "Deletion (CN1)", "DUP": "Duplication (CN3)"}
EXPECTED_LOG2 = {"DEL": math.log2(1 / 2), "DUP": math.log2(3 / 2)}

# What can happen to an event, bottom of the stack first
OUTCOMES = [
    ("pass", "Found, PASS", kit.OUTCOME_COLOURS["found"]),
    ("filtered", "Found, filtered", kit.OUTCOME_COLOURS["called"]),
    ("missed", "Missed", kit.OUTCOME_COLOURS["none"]),
]

LIMITS = [
    "Calls made before injection are left out rather than judged, so real CNVs of these samples "
    "neither help nor hurt.",
    "\"False calls\" are calls absent before injection; some could be caused by injected CNVs in "
    "other samples acting as references.",
    "The SNVs inside each event are called from the original BAM with bcftools (targets padded "
    "by 300 bp) and phased at random: a deletion leaves one allele (0 or 1), a duplication 1/3 "
    "or 2/3. SNVs bcftools misses keep their original fraction.",
    "Mosaic, CN0/CN4 and sex-chromosome events are not part of this design.",
]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def label(size_class):
    """
    Format the size-class label used in the CNV report.

    :param size_class: Named simulation size class.
    :type size_class: str

    :returns: Format the size-class label used in the CNV report.
    :rtype: str
    """
    return SIZE_LABELS.get(size_class, size_class)


def fraction(value, digits=1):
    """
    Format a fractional metric as a percentage, preserving missing values.

    :param value: Value to inspect, convert or format.
    :type value: object
    :param digits: Number of decimal places displayed. Defaults to ``1``.
    :type digits: int

    :returns: Format a fractional metric as a percentage, preserving missing values.
    :rtype: str
    """
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return "–"
    return f"{100 * value:.{digits}f}%"


def number(value, digits=1):
    """
    Format a numeric report value to the requested precision.

    :param value: Value to inspect, convert or format.
    :type value: object
    :param digits: Number of decimal places displayed. Defaults to ``1``.
    :type digits: int

    :returns: Format a numeric report value to the requested precision.
    :rtype: str
    """
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return "–"
    return f"{value:.{digits}f}"


def outcome(row):
    """
    Classify a truth-event row by detection and call-filter outcome.

    :param row: Record being inspected or transformed; its schema is described above.
    :type row: dict or sequence

    :returns: Classification of a truth-event row by detection and call-filter outcome.
    :rtype: str
    """
    if row["detected_PASS"]:
        return "pass"
    if row["detected_reported"]:
        return "filtered"
    return "missed"


def found_point(group, column, tip_prefix):
    """
    Share found of a group, with its 95% interval, as a point of an area chart.

    :param group: Subset of benchmark observations summarized together.
    :type group: pandas.DataFrame
    :param column: Field or column name to retrieve or update.
    :type column: str
    :param tip_prefix: Text prefix used in confidence-interval tooltips.
    :type tip_prefix: str

    :returns: Share found of a group, with its 95% interval, as a point of an area chart.
    :rtype: dict or None
    """
    if group.empty:
        return None
    found = int(group[column].sum())
    p, low, high = kit.wilson(found, len(group))
    tip = f"{tip_prefix}: {found} of {len(group)} found (95% CI {100 * low:.0f}–{100 * high:.0f}%)"
    return {"p": p, "lo": low, "hi": high, "tip": tip}


def line_key(solid, dashed):
    """
    Legend of a solid and a dashed line, in neutral ink.

    :param solid: Labels of solid or dashed series in the chart legend.
    :type solid: str
    :param dashed: Labels of solid or dashed series in the chart legend.
    :type dashed: str

    :returns: Legend of a solid and a dashed line, in neutral ink.
    :rtype: str
    """
    return ('<div class="legend"><span class="key"><svg width="22" height="10"><line x1="0" y1="5" '
            'x2="22" y2="5" style="stroke:var(--ink2);stroke-width:2"/></svg>'
            f'{escape(solid)}</span><span class="key"><svg width="22" height="10"><line x1="0" '
            'y1="5" x2="22" y2="5" style="stroke:var(--ink2);stroke-width:2;stroke-dasharray:5 4"/>'
            f'</svg>{escape(dashed)}</span></div>')


# ---------------------------------------------------------------------------
# Sections
# ---------------------------------------------------------------------------

def metrics(events, calls, call_set, svtype=None):
    """
    Sensitivity (events found), precision (calls that match an event, among those and
    false calls) and F1, for all calls or PASS calls only. Calls already there before
    the simulation count neither way; calls of the wrong type are listed apart.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]
    :param calls: Caller results or unmatched calls used to calculate benchmark metrics.
    :type calls: pandas.DataFrame or sequence[dict]
    :param call_set: Subset of calls used for evaluation, such as all or PASS calls.
    :type call_set: str
    :param svtype: Variant direction, usually DEL or DUP. Defaults to ``None``.
    :type svtype: str or None

    :returns: Sensitivity (events found), precision (calls that match an event, among those
        and false calls) and F1, for all calls or PASS calls only. Calls already there
        before the simulation count neither way; calls of the wrong type are listed apart.
    :rtype: dict
    """
    if svtype:
        events = events[events["svtype"] == svtype]
        calls = calls[calls["svtype"] == svtype]
    if call_set == "PASS":
        calls = calls[calls["pass"].astype(str).str.lower() == "true"]
    found = int(events[f"detected_{call_set}"].sum())
    true_calls = int((calls["class"] == "injected").sum())
    false_calls = int((calls["class"] == "false").sum())
    sensitivity, sens_low, sens_high = kit.wilson(found, len(events))
    precision, prec_low, prec_high = kit.wilson(true_calls, true_calls + false_calls)
    f1 = None
    if sensitivity is not None and precision is not None and sensitivity + precision > 0:
        f1 = 2 * sensitivity * precision / (sensitivity + precision)
    return {"events": len(events), "found": found, "missed": len(events) - found,
            "true_calls": true_calls, "false_calls": false_calls,
            "wrong_type": int((calls["class"] == "wrong_type").sum()),
            "before": int((calls["class"] == "pre_existing").sum()),
            "sensitivity": sensitivity, "sens_low": sens_low, "sens_high": sens_high,
            "precision": precision, "prec_low": prec_low, "prec_high": prec_high, "f1": f1}


def share(value, low=None, high=None):
    """
    Format a percentage with optional lower and upper confidence limits.

    :param value: Value to inspect, convert or format.
    :type value: object
    :param low: Boundary of the scaling or classification interval, as described above.
        Defaults to ``None``.
    :type low: float or None
    :param high: Boundary of the scaling or classification interval, as described above.
        Defaults to ``None``.
    :type high: float or None

    :returns: Format a percentage with optional lower and upper confidence limits.
    :rtype: str
    """
    if value is None:
        return "–"
    text = f"{100 * value:.1f}%"
    if low is not None:
        text += f" ({100 * low:.0f}–{100 * high:.0f}%)"
    return text


def metrics_table(events, calls):
    """
    Render sensitivity, precision and F1 for the evaluated CNV call sets.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]
    :param calls: Caller results or unmatched calls used to calculate benchmark metrics.
    :type calls: pandas.DataFrame or sequence[dict]

    :returns: Rendered sensitivity, precision and F1 for the evaluated CNV call sets.
    :rtype: str
    """
    rows = []
    for call_set, set_name in (("reported", "All calls"), ("PASS", "PASS only")):
        for svtype in [None] + TYPES:
            m = metrics(events, calls, call_set, svtype)
            if m["events"] == 0:
                continue
            if svtype is None:
                name = "<b>All</b>"
            else:
                name = svtype
            rows.append([escape(set_name), name, str(m["events"]), str(m["found"]), str(m["missed"]),
                         str(m["true_calls"]), str(m["false_calls"]), str(m["wrong_type"]),
                         str(m["before"]), share(m["sensitivity"], m["sens_low"], m["sens_high"]),
                         share(m["precision"], m["prec_low"], m["prec_high"]), share(m["f1"])])
    note = ("<p class=\"note\"><b>Sensitivity</b> (recall): simulated CNVs found (calls of the right "
            "type covering at least half of the event's targets) ÷ simulated CNVs. <b>Precision</b>: "
            "calls that match a simulated CNV ÷ (those + false calls). <b>F1</b>: their harmonic mean. "
            "<b>False calls</b>: calls that match no simulated CNV and were not there before the "
            "simulation. Calls already there before may be real CNVs of the sample and count neither "
            "way; calls of the wrong type are shown apart. Intervals are 95% Wilson intervals.</p>")
    return kit.table(["Calls", "Type", "Events", "Found (TP)", "Missed (FN)", "Calls matching (TP)",
                      "False calls (FP)", "Wrong type", "Already before", "Sensitivity", "Precision",
                      "F1"], rows, numeric=tuple(range(2, 12))) + note


def headline(events, calls):
    """
    Render the headline CNV detection and false-call metrics.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]
    :param calls: Caller results or unmatched calls used to calculate benchmark metrics.
    :type calls: pandas.DataFrame or sequence[dict]

    :returns: Rendered the headline CNV detection and false-call metrics.
    :rtype: str
    """
    every = metrics(events, calls, "reported")
    passing = metrics(events, calls, "PASS")
    samples = max(events["sample"].nunique(), 1)
    return kit.tiles([
        kit.tile("Sensitivity", share(every["sensitivity"]),
                 f"{every['found']} of {every['events']} events · {share(passing['sensitivity'])} "
                 f"with PASS calls only"),
        kit.tile("Precision", share(every["precision"]),
                 f"{every['false_calls']} false calls · {share(passing['precision'])} with PASS only"),
        kit.tile("F1", share(every["f1"]), f"{share(passing['f1'])} with PASS calls only"),
        kit.tile("False calls per sample", number(every["false_calls"] / samples),
                 "calls absent before the simulation that match no simulated CNV"),
    ])


def sensitivity_by_size(events):
    """
    Area charts per type: share found by size; the area all calls, the dashed line PASS.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Area charts per type: share found by size; the area all calls, the dashed line
        PASS.
    :rtype: str
    """
    charts = []
    for svtype in TYPES:
        group = events[events["svtype"] == svtype]
        sizes = []
        for s in SIZE_CLASSES:
            if (group["size_class"] == s).any():
                sizes.append(s)
        series = []
        for column, name, dashed in (("detected_reported", "all", False), ("detected_PASS", "PASS", True)):
            points = [found_point(group[group["size_class"] == s], column,
                                  f"{TYPE_NAMES[svtype]}, {s}, {name} calls") for s in sizes]
            series.append({"name": name, "colour": kit.TYPE_COLOURS[svtype], "points": points,
                           "dashed": dashed})
        items = []
        for s in sizes:
            items.append(label(s))
        charts.append((TYPE_NAMES[svtype], kit.area_chart(items, series,
                                                          y_label="Found", x_label="Event size")))
    return line_key("all calls (area: 95% interval)", "PASS calls only") + kit.panels(charts)


def outcomes_by_size(events):
    """
    Stacked areas per type: found with PASS, found but filtered, missed.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Stacked areas per type: found with PASS, found but filtered, missed.
    :rtype: str
    """
    events = events.assign(outcome=events.apply(outcome, axis=1))
    charts = []
    for svtype in TYPES:
        group = events[events["svtype"] == svtype]
        sizes = []
        for s in SIZE_CLASSES:
            if (group["size_class"] == s).any():
                sizes.append(s)
        totals = [int((group["size_class"] == s).sum()) for s in sizes]
        layers = []
        for key, name, colour in OUTCOMES:
            counts = [int(((group["size_class"] == s) & (group["outcome"] == key)).sum()) for s in sizes]
            layers.append({"name": name, "colour": colour, "counts": counts})
        items_2 = []
        for s in sizes:
            items_2.append(label(s))
        charts.append((TYPE_NAMES[svtype], kit.stacked_area(items_2, layers, totals,
                                                            x_label="Event size")))
    items = []
    for _, name, colour in OUTCOMES:
        items.append((name, colour))
    return kit.legend(items) + kit.panels(charts)


def sensitivity_by_targets(events):
    """
    Area charts per type: share found by the number of targets in the event.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Area charts per type: share found by the number of targets in the event.
    :rtype: str
    """
    bins = [("1", 1, 1), ("2", 2, 2), ("3-5", 3, 5), ("6-10", 6, 10), ("11-20", 11, 20),
            ("21-50", 21, 50), ("over 50", 51, 10**9)]
    targets = events["evaluable_targets"]
    used = []
    for b in bins:
        if targets.between(b[1], b[2]).any():
            used.append(b)
    charts = []
    for svtype in TYPES:
        group = events[events["svtype"] == svtype]
        series = []
        for column, name, dashed in (("detected_reported", "all", False), ("detected_PASS", "PASS", True)):
            points = []
            for label_, low, high in used:
                points.append((found_point(group[group["evaluable_targets"].between(low, high)], column,
                    f"{TYPE_NAMES[svtype]}, {label_} targets, {name} calls")))
            series.append({"name": name, "colour": kit.TYPE_COLOURS[svtype], "points": points,
                           "dashed": dashed})
        items = []
        for name, _, _ in used:
            items.append(name)
        charts.append((TYPE_NAMES[svtype], kit.area_chart(items, series,
                                                          y_label="Found",
                                                          x_label="Targets in the event")))
    return line_key("all calls (area: 95% interval)", "PASS calls only") + kit.panels(charts)


def log2_by_size(events):
    """
    Dots: the log2 ratio measured inside each event, by size, against the expected value.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Dots: the log2 ratio measured inside each event, by size, against the expected
        value.
    :rtype: str
    """
    sizes = []
    for s in SIZE_CLASSES:
        if (events["size_class"] == s).any():
            sizes.append(s)
    index = {s: i for i, s in enumerate(sizes)}
    series = []
    for svtype in TYPES:
        rows = events[(events["svtype"] == svtype) & events["observed_log2"].notna()]
        points = []
        for _, r in rows.iterrows():
            if r["size_class"] in index:
                points.append((index[r["size_class"]], float(r["observed_log2"]),
                    f'{r["event_id"]}: log2 {r["observed_log2"]:.2f}'
                    f'{" (found)" if r["detected_reported"] else " (missed)"}'))
        series.append({"name": svtype, "colour": kit.TYPE_COLOURS[svtype], "points": points})
    references = [(EXPECTED_LOG2["DUP"], "CN3"), (0, "CN2"), (EXPECTED_LOG2["DEL"], "CN1")]
    chart_items = []
    for s in sizes:
        chart_items.append(label(s))
    chart = kit.strip_chart(chart_items, series, -1.75, 1.25,
                            [-1.5, -1, -0.5, 0, 0.5, 1], "Median log2 ratio",
                            formatter=lambda v: f"{v:+.1f}" if v else "0", references=references,
                            height=300)
    items = []
    for t in TYPES:
        items.append((TYPE_NAMES[t], kit.TYPE_COLOURS[t]))
    return (f"{kit.legend(items)}<div class=\"single\">{chart}</div>")


def per_sample(events, samples):
    """
    Scatter of sensitivity against noise, and false calls per sample by type.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]
    :param samples: Sample metadata, ordered sample identifiers or sample objects, as
        described above.
    :type samples: pandas.DataFrame or sequence

    :returns: Scatter of sensitivity against noise, and false calls per sample by type.
    :rtype: str
    """
    found = events.groupby("sample")["detected_reported"].mean()
    noise = samples.set_index("sample")["log2_noise"]
    joined = pd.concat([found, noise], axis=1, join="inner").dropna()
    points = []
    for sample, row in joined.iterrows():
        points.append((row["log2_noise"], 100 * row["detected_reported"], kit.TYPE_COLOURS["DEL"],
            f"{sample}: noise {row['log2_noise']:.3f}, {100 * row['detected_reported']:.0f}% found"))
    if len(joined):
        top = max(0.2, math.ceil(joined["log2_noise"].max() * 20) / 20)
    else:
        top = 0.2
    ticks = []
    for i in range(5):
        ticks.append(round(top * i / 4, 3))
    scatter = kit.scatter(points, 0, top, ticks, "Sample log2-ratio noise", 0, 100,
                          [0, 25, 50, 75, 100], "Found (all calls)",
                          x_format=lambda v: f"{v:.2f}", y_format=lambda v: f"{v:.0f}%")
    return f'<div class="single">{scatter}</div>'


def false_calls_per_sample(calls, samples):
    """
    Stacked bars: false calls of each sample, deletions and duplications.

    :param calls: Caller results or unmatched calls used to calculate benchmark metrics.
    :type calls: pandas.DataFrame or sequence[dict]
    :param samples: Sample metadata, ordered sample identifiers or sample objects, as
        described above.
    :type samples: pandas.DataFrame or sequence

    :returns: Stacked bars: false calls of each sample, deletions and duplications.
    :rtype: str
    """
    false = calls[calls["class"] == "false"]
    rows = []
    for sample in samples["sample"]:
        mine = false[false["sample"] == sample]
        deletions = int((mine["svtype"] == "DEL").sum())
        duplications = int((mine["svtype"] == "DUP").sum())
        rows.append((deletions + duplications, sample, [
            (deletions, kit.TYPE_COLOURS["DEL"], f"{sample}: {deletions} false deletions"),
            (duplications, kit.TYPE_COLOURS["DUP"], f"{sample}: {duplications} false duplications"),
        ]))
    rows.sort(key=lambda row: (-row[0], row[1]))
    shown = []
    for r in rows:
        if r[0] > 0:
            shown.append(r)
    if not shown:
        return '<p class="note">No sample has a false call.</p>'
    bars = []
    for total, sample, segments in shown:
        bars.append((sample, segments, f"{total}"))
    note = ""
    if len(shown) < len(rows):
        note = f'<p class="note">{len(rows) - len(shown)} samples without false calls are not shown.</p>'
    items = []
    for t in TYPES:
        items.append((TYPE_NAMES[t], kit.TYPE_COLOURS[t]))
    return (kit.legend(items)
            + kit.bar_rows(bars, "false calls (all calls)", row_height=20) + note)


def per_run(events):
    """
    Render CNV detection results grouped by sequencing run.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Rendered CNV detection results grouped by sequencing run.
    :rtype: str
    """
    runs = sorted(events["run_id"].dropna().unique())
    if len(runs) < 2:
        return ""
    rows = []
    for run in runs:
        group = events[events["run_id"] == run]
        found = int(group["detected_reported"].sum())
        rows.append((run, [(found, kit.OUTCOME_COLOURS["found"], f"{run}: {found} found"),
                           (len(group) - found, kit.OUTCOME_COLOURS["none"],
                            f"{run}: {len(group) - found} missed")],
                     f"{found} of {len(group)} ({percent(found, len(group))})"))
    return kit.section("Per sequencing run", "All samples are analysed together.",
                       kit.legend([("Found", kit.OUTCOME_COLOURS["found"]),
                                   ("Missed", kit.OUTCOME_COLOURS["none"])])
                       + kit.bar_rows(rows, "events", label_width=170))


def summary_table(summary):
    """
    Render the aggregated CNV benchmark metrics table.

    :param summary: Aggregated benchmark metrics.
    :type summary: pandas.DataFrame

    :returns: Rendered the aggregated CNV benchmark metrics table.
    :rtype: str
    """
    headers = ["Method", "Calls", "Sensitivity (95% CI)", "DEL", "DUP", "1 exon", "Whole gene",
               "False calls / sample", "PPV", "Specificity", "chrX/Y calls / sample",
               "PASS before injection / sample (max)"]
    rows = []
    for _, r in summary.iterrows():
        rows.append([escape(r["method"]), escape(r["call_set"]),
                     f'{fraction(r["sensitivity"])} ({fraction(r["sens_lo"], 0)}–{fraction(r["sens_hi"], 0)})',
                     fraction(r["sens_DEL"]), fraction(r["sens_DUP"]), fraction(r["sens_1 exon"]),
                     fraction(r["sens_whole gene"]), number(r["false_calls_per_sample"]),
                     fraction(r["ppv"]), number(r["specificity_median"], 2),
                     number(r["chrXY_calls_per_sample"]),
                     f'{r["baseline_PASS_calls_per_sample"]:.1f} ({int(r["baseline_PASS_calls_max"])})'])
    return kit.table(headers, rows, numeric=tuple(range(2, 12))) + (
        '<p class="note"><b>Sensitivity</b>: injected CNVs found (calls of the right type covering at '
        'least half of the event\'s targets). <b>False calls</b>: calls matching no injected CNV and '
        'not already present before injection. <b>PPV</b>: share of those two kinds of calls that are '
        'true. <b>Specificity</b>: share of non-injected targets not covered by a false call (median '
        'over samples). "reported" counts every VCF record; "PASS" only records without a filter.</p>')


def stages_table(out):
    """
    Render completion and timing information for benchmark stages.

    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path

    :returns: Rendered completion and timing information for benchmark stages.
    :rtype: str
    """
    path = Path(out) / "single_exon_stages.tsv"
    if not path.exists():
        return ""
    stages = pd.read_csv(path, sep="\t", header=[0, 1], index_col=0)
    headers_items = []
    for m, t in stages.columns:
        headers_items.append(f"{m} {t}")
    headers = ["Stage"] + headers_items
    rows = []
    for stage, values in zip(stages.index, stages.values):
        items = []
        for v in values:
            items.append(escape("" if pd.isna(v) else int(v)))
        rows.append([escape(stage)] + items)
    note = ("Furthest stage reached by each injected 1-exon event (from GRAPES2 "
            "*.single_exon_candidates.tsv). vcf: rows reached the VCF; no_signal means no target of "
            "the event passed a cutoff, |z| ≥ 3 or posterior ≥ 0.9. Events found by multi-exon calls "
            "may still show an earlier single-exon stage.")
    return kit.section("Where single-exon events stop", note,
                       kit.table(headers, rows, numeric=tuple(range(1, len(headers)))))


def design_table(truth):
    """
    Render the simulated CNV design grouped by type and size.

    :param truth: Simulated structural variants and their truth annotations.
    :type truth: pandas.DataFrame or sequence[dict]

    :returns: Rendered the simulated CNV design grouped by type and size.
    :rtype: str
    """
    rows = []
    for size in SIZE_CLASSES:
        group = truth[truth["size_class"] == size]
        if group.empty:
            continue
        items = []
        for t in TYPES:
            items.append(str(int((group["svtype"] == t).sum())))
        rows.append([escape(size)] + items)
    return kit.table(["Size", "Deletions", "Duplications"], rows, numeric=(1, 2))


# ---------------------------------------------------------------------------
# Page
# ---------------------------------------------------------------------------

def samples_table(sheet, samples, truth):
    """
    The samples used: run, QC, noise and events simulated in each.

    :param sheet: Sample metadata, ordered sample identifiers or sample objects, as
        described above.
    :type sheet: pandas.DataFrame or sequence
    :param samples: Sample metadata, ordered sample identifiers or sample objects, as
        described above.
    :type samples: pandas.DataFrame or sequence
    :param truth: Simulated structural variants and their truth annotations.
    :type truth: pandas.DataFrame or sequence[dict]

    :returns: The samples used: run, QC, noise and events simulated in each.
    :rtype: str
    """
    metrics = samples.drop_duplicates("sample").set_index("sample")
    rows = []
    for _, sample in sheet.iterrows():
        name = sample["sample"]
        mine = truth[truth["sample"] == name]
        if "qc" in metrics:
            qc = metrics["qc"].get(name, "")
        else:
            qc = ""
        if "log2_noise" in metrics:
            noise = metrics["log2_noise"].get(name)
        else:
            noise = None
        counts_parts = []
        for t in TYPES:
            counts_parts.append(f"{int((mine['svtype'] == t).sum())} {t}")
        counts = " · ".join(counts_parts)
        rows.append([escape(name), escape(sample.get("run_id", "")), escape(qc),
                     number(noise, 3) if noise is not None else "–", str(len(mine)), escape(counts)])
    return kit.table(["Sample", "Run", "QC", "Noise (log2)", "Events", "By type"], rows,
                     numeric=(3, 4), tall=len(rows) > 15)


def event_list(truth):
    """
    Render the detailed table of simulated CNV truth events.

    :param truth: Simulated structural variants and their truth annotations.
    :type truth: pandas.DataFrame or sequence[dict]

    :returns: Rendered the detailed table of simulated CNV truth events.
    :rtype: str
    """
    rows = []
    for _, r in truth.iterrows():
        rows.append([escape(r["sample"]), escape(r["event_id"]), escape(r["svtype"]), escape(r["cn"]),
            escape(r["size_class"]), escape(r["n_targets"]),
            escape(f'{r["chr"]}:{int(r["start"]):,}-{int(r["end"]):,}'),
            escape(f'{int(r["span_bp"]):,}'), escape(r.get("genes", ""))])
    table = kit.table(["Sample", "Event", "Type", "CN", "Size", "Targets", "Position", "Span (bp)",
                       "Genes"], rows, numeric=(5, 7))
    return f"<details><summary>Show all {len(truth)} simulated events</summary>{table}</details>"


SIMULATION_NOTE = (
    "BAMulator removed reads (CN1 deletions) or added copies of them (CN3 duplications) in the "
    "original BAMs. Breakpoints lie in introns or intergenic gaps, so each event covers whole "
    "targets; events go from one exon to 1-10 Mb. Each locus is used by one sample, and loci with a "
    "call before the simulation are avoided.")

MODE_TEXT = {"cohort": "all samples analysed together; references come from the same cohort",
             "per_sample": "each sample analysed alone; references come from the reference panel"}


# The columns of the calls tab: VCF fields under their own names
CALL_COLUMNS = [
    ("outcome", "Outcome", False), ("method", "Method", False), ("CHROM", "CHROM", False),
    ("POS", "POS", True), ("ALT", "ALT", False),
    ("QUAL", "QUAL", True), ("FILTER", "FILTER", False), ("SVTYPE", "SVTYPE", False),
    ("SVLEN", "SVLEN", True),
    ("END", "END", True), ("CN", "CN", True), ("LOG2RATIO", "LOG2RATIO", True),
    ("NREGIONS", "NREGIONS", True), ("ZSCORE", "ZSCORE", True), ("CNV_QUALITY", "CNV_QUALITY", True),
    ("REGION", "REGION", False), ("IMPRECISE", "IMPRECISE", False), ("GT", "GT", False),
    ("match", "Matches", False),
]
OUTCOMES_BY_CLASS = {"injected": "TP", "false": "FP", "pre_existing": "Pre-existing",
                     "wrong_type": "Wrong type"}
CALL_INFO = ["SVTYPE", "SVLEN", "END", "CN", "LOG2RATIO", "NREGIONS", "ZSCORE", "CNV_QUALITY", "REGION"]
CLASS_NAMES = {"injected": "simulated event", "pre_existing": "already before simulation",
               "false": "false call", "wrong_type": "wrong type"}


def read_cnv_vcf(path):
    """
    The records of a GRAPES2 VCF. Read by hand: some INFO values are free text.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path

    :returns: The records of a GRAPES2 VCF. Read by hand: some INFO values are free text.
    :rtype: list
    """
    records = []
    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            info = {}
            for item in fields[7].split(";"):
                key, _, value = item.partition("=")
                if value:
                    info[key] = value
                else:
                    info[key] = True
            genotype = ""
            if len(fields) > 9:
                genotype = dict(zip(fields[8].split(":"), fields[9].split(":"))).get("GT", "")
            record = {"CHROM": fields[0], "POS": int(fields[1]), "ALT": fields[4],
                      "QUAL": None if fields[5] in (".", "") else fields[5],
                      "FILTER": fields[6] if fields[6] not in (".", "") else "PASS",
                      "IMPRECISE": "yes" if "IMPRECISE" in info else "", "GT": genotype}
            for key in CALL_INFO:
                record[key] = info.get(key)
            records.append(record)
    return records


def calls_by_sample(dataset, calls, sheet, methods):
    """
    Every VCF record of the simulated BAMs, per sample, with what it matches.

    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param calls: Caller results or unmatched calls used to calculate benchmark metrics.
    :type calls: pandas.DataFrame or sequence[dict]
    :param sheet: Sample metadata, ordered sample identifiers or sample objects, as
        described above.
    :type sheet: pandas.DataFrame or sequence
    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]

    :returns: Every VCF record of the simulated BAMs, per sample, with what it matches.
    :rtype: dict
    """
    classes = {}
    for _, r in calls.iterrows():
        key = (r["method"], r["sample"], r["chr"], int(r["start"]), int(r["end"]))
        classes[key] = r["class"]
    rows = {}
    for sample in sheet["sample"]:
        records = []
        for method in methods:
            path = Path(dataset) / "simulated" / "calls" / method / sample / f"{sample}.GRAPES2.vcf"
            if not path.exists():
                continue
            for record in read_cnv_vcf(path):
                record["method"] = method
                if str(record.get("END") or "").isdigit():
                    end = int(record["END"])
                else:
                    end = 0
                found = classes.get((method, sample, record["CHROM"], record["POS"], end), "")
                record["match"] = CLASS_NAMES.get(found, found)
                record["outcome"] = OUTCOMES_BY_CLASS.get(found, "")
                records.append(record)
        rows[sample] = records
    return rows


def write_report(out, dataset, methods, commit, title="real"):
    """
    Write OUT/report.html: an overview tab and a tab with every call.
    out: the experiment folder (tables and calls/); dataset: the dataset
    folder (truth.tsv, samples.tsv).
    methods: {name: {"args": [...], "mode": "cohort" | "per_sample"}}.
    title: what the BAMs are, for the text (e.g. "CREv4 exome").

    :param out: Benchmark dataset, experiment or output directory, as named.
    :type out: str or pathlib.Path
    :param dataset: Benchmark dataset, experiment or output directory, as named.
    :type dataset: str or pathlib.Path
    :param methods: Caller configurations or method names included in the benchmark.
    :type methods: dict or sequence[str]
    :param commit: Source revision recorded in the report.
    :type commit: str
    :param title: Text included in the returned label or report. Defaults to ``'real'``.
    :type title: str

    :returns: None.
    :rtype: None
    """
    out = Path(out)
    dataset = Path(dataset)
    all_events = pd.read_csv(out / "events.tsv", sep="\t")
    all_calls = pd.read_csv(out / "calls.tsv", sep="\t")
    all_samples = pd.read_csv(out / "samples_metrics.tsv", sep="\t")
    summary = pd.read_csv(out / "summary.tsv", sep="\t")
    truth = pd.read_csv(dataset / "truth.tsv", sep="\t")
    sheet = pd.read_csv(dataset / "samples.tsv", sep="\t", dtype=str)
    evaluable = all_events[all_events["evaluable_targets"] > 0]
    names = []
    for m in methods:
        if m in set(evaluable["method"]):
            names.append(m)

    design = [
        kit.section("Samples used", f"{len(sheet)} {escape(title)} BAMs.",
                    samples_table(sheet, all_samples, truth)),
        kit.section("Simulated CNVs", SIMULATION_NOTE, design_table(truth) + event_list(truth)),
    ]
    performance = []
    signal = []
    for index, method in enumerate(names):
        events = evaluable[evaluable["method"] == method]
        calls = all_calls[all_calls["method"] == method]
        samples = all_samples[all_samples["method"] == method]
        if len(names) > 1:
            prefix = f"{method}: "
        else:
            prefix = ""
        if index == 0:
            performance.append(headline(events, calls))
        performance += [
            kit.section(f"{prefix}Sensitivity, precision and F1", "", metrics_table(events, calls)),
            kit.section(f"{prefix}Found, by type and size",
                        "Share of the simulated CNVs found, by size. The solid line and its area count "
                        "every call; the light band is its 95% interval; the dashed line counts only "
                        "PASS calls. Hover over a point for the counts.", sensitivity_by_size(events)),
            kit.section(f"{prefix}What happened to each event",
                        "For each size, the share of events found by a PASS call, found only by "
                        "filtered calls, or missed.", outcomes_by_size(events)),
            kit.section(f"{prefix}Found, by targets in the event",
                        "The number of targets matters more than the length: a CNV is seen through "
                        "the targets it covers.", sensitivity_by_targets(events)),
            per_run(events),
        ]
        signal += [
            kit.section(f"{prefix}Did the simulation change the depth?",
                        "Median log2 ratio that GRAPES2 measured inside each event; the bar is the "
                        "median per size. Dashed lines: expected values (CN3 +0.58, CN2 0, CN1 −1). "
                        "Values near 0 mean the event barely changed the depth.", log2_by_size(events)),
            kit.section(f"{prefix}Sample quality",
                        "Each dot is one sample: noisier samples (right) usually lose sensitivity.",
                        per_sample(events, samples)),
            kit.section(f"{prefix}False calls per sample",
                        "Calls that match no simulated CNV and were not there before the simulation.",
                        false_calls_per_sample(calls, samples)),
        ]
    performance.append(kit.section("More metrics", "", summary_table(summary)))
    signal.append(stages_table(out))
    method_items_parts = []
    for m, c in methods.items():
        method_items_parts.append((f"<li><b>{escape(m)}</b> ({escape(MODE_TEXT[c['mode']])}): "
            f"<code>{escape(' '.join(c['args']) or '(defaults)')}</code></li>"))
    method_items = "".join(method_items_parts)
    run_parts = []
    for x in LIMITS:
        run_parts.append(f"<li>{escape(x)}</li>")
    run = [
        kit.section("Methods compared", "", f"<ul>{method_items}</ul>"),
        kit.section("Read these numbers with care", "",
                    f'<ul>{"".join(run_parts)}</ul>'),
    ]
    calls_tab = kit.section(
        "Calls of the simulated BAMs",
        "Every record of the GRAPES2 VCF of each sample after the simulation, for every method. "
        "Outcome: TP, the call found a simulated CNV; FP, it matches none and was not there before "
        "the simulation; Pre-existing, already there before (not counted); Wrong type, a deletion "
        "called as a duplication or the reverse (not counted). The PASS-only metrics count only the "
        "rows with FILTER PASS.", kit.calls_browser(CALL_COLUMNS, calls_by_sample(dataset, all_calls, sheet, names)))

    runs = ", ".join(sorted(sheet["run_id"].unique()))
    subtitle = (f"{len(truth)} CNVs simulated in {sheet['sample'].nunique()} BAMs from {runs} · "
                f"GRAPES2 {commit} · {datetime.date.today().isoformat()}")
    page_parts = []
    for x in signal:
        if x:
            page_parts.append(x)
    page_parts_2 = []
    for x in performance:
        if x:
            page_parts_2.append(x)
    page = kit.page("CNV Benchmark Report", "CNV benchmark", subtitle,
                    [("Samples & design", "".join(design)),
                     ("Performance", "".join(page_parts_2)),
                     ("Signal & samples", "".join(page_parts)),
                     ("Calls (VCF)", calls_tab),
                     ("Run", "".join(run))])
    (out / "report.html").write_text(page)
