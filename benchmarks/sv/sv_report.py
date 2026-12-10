"""HTML report of the breakpoint (SV) benchmark.

One self-contained page, written from the tables of sv_benchmark.py
(truth.tsv and other_calls.tsv) and the settings of the run. Charts and page
come from benchmarks/report_kit.py, shared with the CNV benchmark.
"""

import datetime
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import report_kit as kit  # noqa: E402
from report_kit import escape, percent  # noqa: E402

TYPES = ["DEL", "DUP", "INV", "BND", "DEL_INV"]
SIZED_TYPES = ["DEL", "DUP", "INV", "DEL_INV"]   # translocations have no size
TYPE_NAMES = {"DEL": "Deletion", "DUP": "Duplication", "INV": "Inversion", "BND": "Translocation",
              "DEL_INV": "Inversion with deletions"}
COVERED_NAMES = {"both": "both breakpoints in targets", "one": "one breakpoint in targets"}

# Expected altered fraction of a heterozygous event
EXPECTED_VAF = {"both": 0.5, "one": 0.25}

# Detection rate bins and their blue steps (validated as an ordinal ramp)
RATE_STEPS = [
    (1.0, "#1757ac", "#ffffff"),   # all found
    (0.8, "#257de0", "#ffffff"),
    (0.5, "#519ced", "#0b0b0b"),
    (0.0, "#84b9f3", "#0b0b0b"),   # fewer than half found
]

# What can happen to an event, bottom of the stack first
OUTCOMES = [
    ("found", "Found, precise", kit.OUTCOME_COLOURS["found"]),
    ("imprecise", "Found, imprecise", kit.OUTCOME_COLOURS["imprecise"]),
    ("called", "Called but filtered or another type", kit.OUTCOME_COLOURS["called"]),
    ("none", "Nothing called", kit.OUTCOME_COLOURS["none"]),
]

CAVEATS = [
    "Events were placed where the panel has depth, mostly in unique sequence. "
    "Real SVs are more often in repeats and poorly covered regions.",
    "BAMulator makes clean junctions. Real ones have more complex insertions, "
    "microhomology and nearby SNVs.",
    "All events are heterozygous: mosaic and low-fraction events are not tested.",
    "Each cell has only 6 or 12 events: one miss changes it by 8-17%. The bands "
    "of the area charts show this uncertainty.",
    "Some settings were chosen on these same events (the 25% expected fraction "
    "at uncovered breakpoints, the minimum size). A run on new samples is a fairer estimate.",
    "Only the targets near the events are called, unless --full_panel is used, "
    "so false calls are undercounted.",
]


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def size_label(size):
    """
    Format a simulated SV size as a human-readable report label.

    :param size: Variant or interval length in bases.
    :type size: int

    :returns: Format a simulated SV size as a human-readable report label.
    :rtype: str
    """
    size = int(size)
    if size == 0:
        return "any"
    if size >= 1000:
        return f"{size // 1000} kb"
    return f"{size} bp"


def detected(events):
    """
    Select truth events detected by the caller.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Select truth events detected by the caller.
    :rtype: bool
    """
    return events["status"].str.startswith("PASS")


def is_true(column):
    """
    Interpret serialized truth labels as a Boolean selection mask.

    :param column: Field or column name to retrieve or update.
    :type column: str

    :returns: Interpret serialized truth labels as a Boolean selection mask.
    :rtype: bool
    """
    return column.astype(str).str.lower() == "true"


def outcome(status):
    """
    The outcome group of a status of truth.tsv.

    :param status: Stage status or explanation recorded in the analysis diagnostics.
    :type status: str

    :returns: The outcome group of a status of truth.tsv.
    :rtype: str
    """
    # Both junctions of a DEL_INV, as one event or not
    if status.startswith("PASS precise"):
        return "found"
    if status.startswith("PASS"):
        return "imprecise"
    if status.startswith("filtered") or status.startswith("other type"):
        return "called"
    if status.startswith("one junction"):
        return "called"
    return "none"


def position(row):
    """
    Format the first and partner breakpoint coordinates of an event.

    :param row: Record being inspected or transformed; its schema is described above.
    :type row: dict or sequence

    :returns: Format the first and partner breakpoint coordinates of an event.
    :rtype: str
    """
    first = f'{row["chrom1"]}:{int(row["cut1"]):,}'
    if pd.isna(row["cut2"]):
        return first
    if row["chrom2"] == row["chrom1"]:
        return f'{first}–{int(row["cut2"]):,}'
    return f'{first} · {row["chrom2"]}:{int(row["cut2"]):,}'


def type_legend(types):
    """
    Render the colours assigned to structural-variant types.

    :param types: Variant types displayed in the report legend.
    :type types: sequence[str]

    :returns: Rendered the colours assigned to structural-variant types.
    :rtype: str
    """
    items = []
    for t in types:
        items.append((TYPE_NAMES[t], kit.TYPE_COLOURS[t]))
    return kit.legend(items)


def present_types(events, types):
    """
    The types of ``types`` that the events have, in that order, so that a
    legend does not list types that are not in the benchmark.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame
    :param types: Variant types, in legend order.
    :type types: sequence[str]

    :returns: The types with at least one event.
    :rtype: list[str]
    """
    present = []
    for t in types:
        if (events["svtype"] == t).any():
            present.append(t)
    return present


# ---------------------------------------------------------------------------
# Sections
# ---------------------------------------------------------------------------

def metrics(events, others, svtype=None):
    """
    Sensitivity, precision and F1 of one type (or all). A found event is one true
    positive call; a passing call that matches no event and was not in the original
    BAM is a false positive. Calls already there before the simulation count neither way.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]
    :param others: Caller results or unmatched calls used to calculate benchmark metrics.
    :type others: pandas.DataFrame or sequence[dict]
    :param svtype: Variant direction, usually DEL or DUP. Defaults to ``None``.
    :type svtype: str or None

    :returns: Sensitivity, precision and F1 of one type (or all). A found event is one true
        positive call; a passing call that matches no event and was not in the original BAM
        is a false positive. Calls already there before the simulation count neither way.
    :rtype: dict
    """
    if svtype:
        events = events[events["svtype"] == svtype]
        others = others[others["svtype"] == svtype]
    found = int(detected(events).sum())
    missed = len(events) - found
    false = int((others["origin"] == "new").sum())
    before = len(others) - false
    sensitivity, sens_low, sens_high = kit.wilson(found, len(events))
    precision, prec_low, prec_high = kit.wilson(found, found + false)
    f1 = None
    if sensitivity is not None and precision is not None and sensitivity + precision > 0:
        f1 = 2 * sensitivity * precision / (sensitivity + precision)
    calls = events[detected(events)]
    genotypes = int((calls["genotype"] == "0/1").sum())
    return {"events": len(events), "found": found, "missed": missed, "false": false,
            "before": before, "sensitivity": sensitivity, "sens_low": sens_low,
            "sens_high": sens_high, "precision": precision, "prec_low": prec_low,
            "prec_high": prec_high, "f1": f1, "genotypes": genotypes, "called": len(calls)}


def share(value, low=None, high=None):
    """
    Format a detection percentage and optional confidence interval.

    :param value: Value to inspect, convert or format.
    :type value: object
    :param low: Boundary of the scaling or classification interval, as described above.
        Defaults to ``None``.
    :type low: float or None
    :param high: Boundary of the scaling or classification interval, as described above.
        Defaults to ``None``.
    :type high: float or None

    :returns: Format a detection percentage and optional confidence interval.
    :rtype: str
    """
    if value is None:
        return "–"
    text = f"{100 * value:.1f}%"
    if low is not None:
        text += f" ({100 * low:.0f}–{100 * high:.0f}%)"
    return text


def metrics_table(events, others):
    """
    Render sensitivity, precision and F1 by structural-variant type.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]
    :param others: Caller results or unmatched calls used to calculate benchmark metrics.
    :type others: pandas.DataFrame or sequence[dict]

    :returns: Rendered sensitivity, precision and F1 by structural-variant type.
    :rtype: str
    """
    rows = []
    for svtype in [None] + TYPES:
        m = metrics(events, others, svtype)
        if m["events"] == 0:
            continue
        if svtype is None:
            name = "<b>All</b>"
        else:
            name = escape(TYPE_NAMES[svtype])
        rows.append([name, str(m["events"]), str(m["found"]), str(m["missed"]), str(m["false"]),
                     str(m["before"]), share(m["sensitivity"], m["sens_low"], m["sens_high"]),
                     share(m["precision"], m["prec_low"], m["prec_high"]), share(m["f1"]),
                     percent(m["genotypes"], m["called"])])
    note = ("<p class=\"note\"><b>Sensitivity</b> (recall): simulated events found ÷ simulated "
            "events. <b>Precision</b>: calls that found an event ÷ (those + false calls). <b>F1</b>: "
            "their harmonic mean. <b>False calls</b>: passing calls that match no simulated event and "
            "were not in the original BAM. Calls already there before the simulation may be real "
            "variants or artefacts of the sample; they count neither way. Intervals are 95% Wilson "
            "intervals. <b>Genotype</b>: found events called 0/1.</p>")
    return kit.table(["Type", "Events", "Found (TP)", "Missed (FN)", "False calls (FP)",
                      "Already before", "Sensitivity", "Precision", "F1", "Genotype"], rows,
                     numeric=tuple(range(1, 10))) + note


def headline(events, others):
    """
    Render headline detection and false-call counts for the SV benchmark.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]
    :param others: Caller results or unmatched calls used to calculate benchmark metrics.
    :type others: pandas.DataFrame or sequence[dict]

    :returns: Rendered headline detection and false-call counts for the SV benchmark.
    :rtype: str
    """
    m = metrics(events, others)
    return kit.tiles([
        kit.tile("Sensitivity", share(m["sensitivity"]),
                 f"{m['found']} of {m['events']} events · 95% CI "
                 f"{100 * m['sens_low']:.0f}–{100 * m['sens_high']:.0f}%"),
        kit.tile("Precision", share(m["precision"]),
                 f"{m['false']} false calls · {m['before']} more were there before the simulation"),
        kit.tile("F1", share(m["f1"]), "harmonic mean of sensitivity and precision"),
        kit.tile("Correct genotype", percent(m["genotypes"], m["called"]),
                 f"{m['genotypes']} of {m['called']} found events are 0/1"),
    ])


def sensitivity_by_size(events):
    """
    Area charts: share found by size, one panel per type. The area is the events
    with both breakpoints in targets, the dashed line those with one.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Area charts: share found by size, one panel per type. The area is the events
        with both breakpoints in targets, the dashed line those with one.
    :rtype: str
    """
    charts = []
    for svtype in SIZED_TYPES:
        group = events[events["svtype"] == svtype]
        if group.empty:
            continue
        sizes = sorted(group["size"].unique())
        series = []
        for covered in ("both", "one"):
            points = []
            for size in sizes:
                cell = group[(group["covered"] == covered) & (group["size"] == size)]
                if cell.empty:
                    points.append(None)
                    continue
                found = int(detected(cell).sum())
                p, low, high = kit.wilson(found, len(cell))
                tip = (f"{TYPE_NAMES[svtype]} {size_label(size)}, {COVERED_NAMES[covered]}: "
                       f"{found} of {len(cell)} found (95% CI {100 * low:.0f}–{100 * high:.0f}%)")
                points.append({"p": p, "lo": low, "hi": high, "tip": tip})
            if any(points):
                series.append({"name": covered, "colour": kit.TYPE_COLOURS[svtype],
                               "points": points, "dashed": covered == "one"})
        chart_items = []
        for s in sizes:
            chart_items.append(size_label(s))
        chart = kit.area_chart(chart_items, series, y_label="Found",
                               x_label="Event size")
        charts.append((TYPE_NAMES[svtype], chart))
    bnd = events[events["svtype"] == "BND"]
    note = ""
    if not bnd.empty:
        note = (f'<p class="note">Translocations have no size: {int(detected(bnd).sum())} of '
                f'{len(bnd)} found.</p>')
    key = ('<div class="legend"><span class="key"><svg width="22" height="10"><line x1="0" y1="5" '
           'x2="22" y2="5" style="stroke:var(--ink2);stroke-width:2"/></svg>both breakpoints in targets '
           '(area: 95% interval)</span><span class="key"><svg width="22" height="10"><line x1="0" '
           'y1="5" x2="22" y2="5" style="stroke:var(--ink2);stroke-width:2;stroke-dasharray:5 4"/>'
           '</svg>one breakpoint in targets</span></div>')
    return key + kit.panels(charts) + note


def outcomes_by_size(events):
    """
    Stacked areas: what happened to the events of each size, one panel per type.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Stacked areas: what happened to the events of each size, one panel per type.
    :rtype: str
    """
    events = events.assign(outcome=events["status"].map(outcome))
    charts = []
    for svtype in SIZED_TYPES:
        group = events[events["svtype"] == svtype]
        if group.empty:
            continue
        sizes = sorted(group["size"].unique())
        totals = []
        for s in sizes:
            totals.append(int((group["size"] == s).sum()))
        layers = []
        for key, name, colour in OUTCOMES:
            counts = [int(((group["size"] == s) & (group["outcome"] == key)).sum()) for s in sizes]
            layers.append({"name": name, "colour": colour, "counts": counts})
        items_2 = []
        for s in sizes:
            items_2.append(size_label(s))
        charts.append((TYPE_NAMES[svtype], kit.stacked_area(items_2, layers,
                                                            totals, x_label="Event size")))
    items = []
    for _, name, colour in OUTCOMES:
        items.append((name, colour))
    return kit.legend(items) + kit.panels(charts)


def rate_colours(rate):
    """
    Choose foreground and background colours for a detection rate.

    :param rate: Detection rate used to select a report colour.
    :type rate: float

    :returns: Choose foreground and background colours for a detection rate.
    :rtype: tuple[str, str]
    """
    for floor, fill, ink in RATE_STEPS:
        if rate >= floor:
            return fill, ink
    return RATE_STEPS[-1][1], RATE_STEPS[-1][2]


def detection_grid(events):
    """
    Type and breakpoint coverage in rows, size in columns: found of total in each cell.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Type and breakpoint coverage in rows, size in columns: found of total in each
        cell.
    :rtype: str
    """
    sizes = sorted(events["size"].unique())
    header_parts = []
    for s in sizes:
        header_parts.append(f"<th>{escape(size_label(s))}</th>")
    header = "".join(header_parts)
    rows = []
    for svtype in TYPES:
        for covered in ("both", "one"):
            group = events[(events["svtype"] == svtype) & (events["covered"] == covered)]
            if group.empty:
                continue
            cells = []
            for size in sizes:
                cell = group[group["size"] == size]
                if cell.empty:
                    cells.append('<td class="blank"></td>')
                    continue
                found = int(detected(cell).sum())
                fill, ink = rate_colours(found / len(cell))
                missed = cell[~detected(cell)]
                tip = (f"{TYPE_NAMES[svtype]} {size_label(size)}, {COVERED_NAMES[covered]}: "
                       f"{found} of {len(cell)} found")
                if not missed.empty:
                    parts = []
                    for _, r in missed.iterrows():
                        parts.append(f'{r["event"]} ({r["status"]})')
                    tip += f'. Missed: {"; ".join(parts)}'
                cells.append(f'<td class="cell" style="background:{fill};color:{ink}" '
                             f'data-tip="{escape(tip)}" tabindex="0">{found}/{len(cell)}</td>')
            label = f'{TYPE_NAMES[svtype]}<span class="sub">{COVERED_NAMES[covered]}</span>'
            rows.append(f'<tr><th class="rowhead">{label}</th>{"".join(cells)}</tr>')

    legend_items = []
    for (_, fill, _), text in zip(RATE_STEPS, ["all found", "80% or more", "50% or more", "under 50%"]):
        legend_items.append((text, fill))
    legend = kit.legend(legend_items)
    return (legend + f'<div class="scroll"><table class="grid"><thead><tr><th></th>{header}</tr>'
            f'</thead><tbody>{"".join(rows)}</tbody></table></div>')


def by_size_strips(events, column, y_label, y_max, ticks, formatter, references_by_cover, value_text):
    """
    Dot charts of one value of the found events, by size, with both or one breakpoint in targets.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]
    :param column: Field or column name to retrieve or update.
    :type column: str
    :param y_label: Label displayed beside the corresponding chart axis.
    :type y_label: str
    :param y_max: Displayed lower or upper axis bound.
    :type y_max: float
    :param ticks: Axis tick positions.
    :type ticks: sequence[float]
    :param formatter: Callable used to evaluate values or format labels.
    :type formatter: callable
    :param references_by_cover: Expected chart reference values grouped by
        breakpoint-coverage class.
    :type references_by_cover: dict
    :param value_text: Formatter producing a tooltip label from an observed value.
    :type value_text: callable

    :returns: Dot charts of one value of the found events, by size, with both or one
        breakpoint in targets.
    :rtype: str
    """
    found = events[detected(events) & events[column].notna() & events["svtype"].isin(SIZED_TYPES)]
    charts = []
    for covered in ("both", "one"):
        group = found[found["covered"] == covered]
        if group.empty:
            continue
        sizes = sorted(group["size"].unique())
        index = {}
        for i, size in enumerate(sizes):
            index[size] = i
        series = []
        for svtype in SIZED_TYPES:
            rows = group[group["svtype"] == svtype]
            if rows.empty:
                continue
            points = []
            for _, r in rows.iterrows():
                points.append((index[r["size"]], float(r[column]),
                    f'{r["event"]}: {value_text(r[column])}'))
            series.append({"name": svtype, "colour": kit.TYPE_COLOURS[svtype], "points": points})
        chart_items = []
        for s in sizes:
            chart_items.append(size_label(s))
        chart = kit.strip_chart(chart_items, series, 0, y_max, ticks, y_label,
                                formatter=formatter, references=references_by_cover(covered))
        charts.append((COVERED_NAMES[covered].capitalize(), chart))
    return type_legend(present_types(events, SIZED_TYPES)) + kit.panels(charts)


def vaf_by_size(events):
    """
    Render observed alternate-read fractions by simulated event size.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Rendered observed alternate-read fractions by simulated event size.
    :rtype: str
    """
    def references(covered):
        """
        Return expected reference lines for a breakpoint-coverage chart series.

        :param covered: Required number of event breakpoints covered by targets.
        :type covered: int

        :returns: Expected reference lines for a breakpoint-coverage chart series.
        :rtype: list
        """
        expected = EXPECTED_VAF[covered]
        return [(100 * expected, f"{100 * expected:.0f}% expected")]

    events = events.assign(vaf_percent=100 * pd.to_numeric(events["vaf"], errors="coerce"))
    return by_size_strips(events, "vaf_percent", "Altered fraction", 100, [0, 25, 50, 75, 100],
                          lambda v: f"{v:.0f}%", references, lambda v: f"{v:.0f}% altered")


def support_by_size(events):
    """
    Render split-read and paired-read support by simulated event size.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Rendered split-read and paired-read support by simulated event size.
    :rtype: str
    """
    values = pd.to_numeric(events.loc[detected(events), "support"], errors="coerce").dropna()
    if len(values):
        top = max(100, int(values.quantile(0.98) // 100 + 1) * 100)
    else:
        top = 100
    ticks = []
    for i in range(5):
        ticks.append(round(top * i / 4))
    events = events.assign(support_value=pd.to_numeric(events["support"], errors="coerce"))
    return by_size_strips(events, "support_value", "Supporting fragments", top, ticks,
                          lambda v: f"{v:g}", lambda covered: [],
                          lambda v: f"{int(v)} supporting fragments")


def evidence_mix(events):
    """
    Bars: median split reads and pairs of the found events, by type.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Bars: median split reads and pairs of the found events, by type.
    :rtype: str
    """
    found = events[detected(events)]
    rows = []
    for svtype in TYPES:
        group = found[found["svtype"] == svtype]
        if group.empty:
            continue
        split = float(pd.to_numeric(group["split_reads"], errors="coerce").median())
        pairs = float(pd.to_numeric(group["pairs"], errors="coerce").median())
        rows.append((TYPE_NAMES[svtype], [
            (split, kit.OUTCOME_COLOURS["found"], f"{TYPE_NAMES[svtype]}: median {split:g} split reads"),
            (pairs, kit.OUTCOME_COLOURS["imprecise"], f"{TYPE_NAMES[svtype]}: median {pairs:g} pairs"),
        ], f"{split:g} + {pairs:g}"))
    return (kit.legend([("Split reads", kit.OUTCOME_COLOURS["found"]),
                        ("Discordant pairs", kit.OUTCOME_COLOURS["imprecise"])])
            + kit.bar_rows(rows, "median per event"))


def cut_accuracy(events):
    """
    Bars: how far the called breakpoints are from the true ones, by type.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Bars: how far the called breakpoints are from the true ones, by type.
    :rtype: str
    """
    found = events[detected(events)].copy()
    found["error"] = pd.concat([pd.to_numeric(found["cut1_error"], errors="coerce"),
                                pd.to_numeric(found["cut2_error"], errors="coerce")], axis=1).max(axis=1)
    bins = [("exact", 0, 0), ("1 bp", 1, 1), ("2-5 bp", 2, 5), ("6-50 bp", 6, 50), ("over 50 bp", 51, 10**9)]
    rows = []
    for label, low, high in bins:
        segments = []
        total = 0
        for svtype in TYPES:
            count = int(((found["svtype"] == svtype) & found["error"].between(low, high)).sum())
            total += count
            segments.append((count, kit.TYPE_COLOURS[svtype],
                             f"{TYPE_NAMES[svtype]}: {count} events with the furthest breakpoint {label} away"))
        rows.append((label, segments, f"{total} ({percent(total, len(found))})"))
    return type_legend(present_types(events, TYPES)) + kit.bar_rows(rows, "found events")


def genotype_table(events):
    """
    Render called genotypes of the detected truth events.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Rendered called genotypes of the detected truth events.
    :rtype: str
    """
    calls = events[detected(events)]
    order = ["0/1", "1/1", "."]
    rows = []
    for covered in ("both", "one"):
        for svtype in TYPES:
            group = calls[(calls["covered"] == covered) & (calls["svtype"] == svtype)]
            if group.empty:
                continue
            counts = group["genotype"].fillna(".").value_counts()
            cells = []
            for g in order:
                cells.append(f"{int(counts.get(g, 0))}")
            rows.append([escape(COVERED_NAMES[covered]), escape(TYPE_NAMES[svtype]), *cells,
                         percent(int(counts.get("0/1", 0)), len(group))])
    return kit.table(["Breakpoints", "Type", "0/1 (expected)", "1/1", "missing", "Correct"], rows,
                     numeric=(2, 3, 4, 5))


def masked_chart(events, others):
    """
    Render event and call counts inside and outside difficult-region masks.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]
    :param others: Caller results or unmatched calls used to calculate benchmark metrics.
    :type others: pandas.DataFrame or sequence[dict]

    :returns: Rendered event and call counts inside and outside difficult-region masks.
    :rtype: str
    """
    calls = events[detected(events)]
    rows = []
    for name, table in (("True events found", calls), ("False calls", others)):
        if "masked" in table:
            masked = int(is_true(table["masked"]).sum())
        else:
            masked = 0
        rows.append((name, [
            (masked, kit.OUTCOME_COLOURS["called"], f"{name}: {masked} MASKED"),
            (len(table) - masked, kit.OUTCOME_COLOURS["none"], f"{name}: {len(table) - masked} not MASKED"),
        ], f"{masked} of {len(table)} MASKED ({percent(masked, len(table))})"))
    return (kit.legend([("MASKED", kit.OUTCOME_COLOURS["called"]),
                        ("not MASKED", kit.OUTCOME_COLOURS["none"])])
            + kit.bar_rows(rows, "calls", label_width=140))


def missed_table(events):
    """
    Render the truth events that the structural-variant caller missed.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Rendered the truth events that the structural-variant caller missed.
    :rtype: str
    """
    missed = events[~detected(events)]
    rows = []
    for _, r in missed.iterrows():
        rows.append([escape(r["sample"]), escape(r["event"]), escape(TYPE_NAMES.get(r["svtype"], r["svtype"])),
            escape(size_label(r["size"])), escape(r["covered"]), escape(position(r)),
            escape("yes" if str(r.get("in_repeat")) == "True" else "no"), escape(r["status"])])
    return kit.table(["Sample", "Event", "Type", "Size", "Breakpoints in targets", "Position", "In repeat",
                      "Result"], rows)


def false_calls(others, events):
    """
    Bars per sample (new and already there), then the table.

    :param others: Caller results or unmatched calls used to calculate benchmark metrics.
    :type others: pandas.DataFrame or sequence[dict]
    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Bars per sample (new and already there), then the table.
    :rtype: str
    """
    rows = []
    for sample in events["sample"].unique():
        calls = others[others["sample"] == sample]
        new = int((calls["origin"] == "new").sum())
        before = len(calls) - new
        rows.append((sample, [
            (new, kit.OUTCOME_COLOURS["called"], f"{sample}: {new} new false calls"),
            (before, kit.OUTCOME_COLOURS["none"], f"{sample}: {before} calls already there before"),
        ], f"{new} new · {before} before"))
    bars = (kit.legend([("New after injection", kit.OUTCOME_COLOURS["called"]),
                        ("Already before injection", kit.OUTCOME_COLOURS["none"])])
            + kit.bar_rows(rows, "passing calls not injected"))

    table_rows = []
    for _, r in others.sort_values(["origin", "sample"], ascending=[False, True]).iterrows():
        table_rows.append([escape(r["sample"]), escape(r["origin"]),
                           escape(TYPE_NAMES.get(r["svtype"], r["svtype"])), escape(r["precision"]),
                           escape(int(r["support"])),
                           escape("yes" if str(r.get("masked")) == "True" else "no"),
                           escape(position(r))])
    table = kit.table(["Sample", "Origin", "Type", "Precision", "Support", "MASKED", "Position"],
                      table_rows, numeric=(4,))
    return bars + table


def sample_table(events, others):
    """
    Render per-sample detection and unmatched-call summaries.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]
    :param others: Caller results or unmatched calls used to calculate benchmark metrics.
    :type others: pandas.DataFrame or sequence[dict]

    :returns: Rendered per-sample detection and unmatched-call summaries.
    :rtype: str
    """
    rows = []
    for sample, group in events.groupby("sample", sort=False):
        calls = others[others["sample"] == sample]
        found = int(detected(group).sum())
        rows.append([escape(sample), f"{found}/{len(group)}", percent(found, len(group)),
                     str(int((calls["origin"] == "new").sum())),
                     str(int((calls["origin"] != "new").sum()))])
    return kit.table(["Sample", "Found", "Sensitivity", "New false calls", "Already before injection"],
                     rows, numeric=(1, 2, 3, 4))


def settings_list(info):
    """
    Render caller and simulation settings recorded by the benchmark.

    :param info: VCF INFO fields keyed by annotation name.
    :type info: dict

    :returns: Rendered caller and simulation settings recorded by the benchmark.
    :rtype: str
    """
    items_parts = []
    for k, v in info.items():
        items_parts.append(f"<dt>{escape(k)}</dt><dd>{escape(v)}</dd>")
    items = "".join(items_parts)
    return f"<dl>{items}</dl>"


# ---------------------------------------------------------------------------
# Page
# ---------------------------------------------------------------------------

def samples_table(samples, events):
    """
    The samples used: run, original BAM and events simulated in each.

    :param samples: Sample metadata, ordered sample identifiers or sample objects, as
        described above.
    :type samples: pandas.DataFrame or sequence
    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: The samples used: run, original BAM and events simulated in each.
    :rtype: str
    """
    rows = []
    for _, sample in samples.iterrows():
        mine = events[events["sample"] == sample["sample"]]
        counts_parts = []
        for t in TYPES:
            counts_parts.append(f"{int((mine['svtype'] == t).sum())} {t}")
        counts = " · ".join(counts_parts)
        rows.append([escape(sample["sample"]), escape(sample.get("run_id", "")),
                     str(len(mine)), escape(counts), f'<code>{escape(sample.get("bam", ""))}</code>'])
    return kit.table(["Sample", "Run", "Events", "By type", "Original BAM"], rows, numeric=(2,))


def design_table(events):
    """
    Events simulated per type, breakpoint coverage and size, over all samples.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Events simulated per type, breakpoint coverage and size, over all samples.
    :rtype: str
    """
    sizes = sorted(events["size"].unique())
    rows = []
    for svtype in TYPES:
        for covered in ("both", "one"):
            group = events[(events["svtype"] == svtype) & (events["covered"] == covered)]
            if group.empty:
                continue
            cells = []
            for size in sizes:
                cells.append(str(int((group["size"] == size).sum())) or "")
            cells = [c if c != "0" else "" for c in cells]
            rows.append([escape(TYPE_NAMES[svtype]), escape(COVERED_NAMES[covered]), *cells,
                         str(len(group))])
    total_items = []
    for s in sizes:
        total_items.append(str(int((events["size"] == s).sum())))
    total = ["", "<b>Total</b>"] + total_items + [
        f"<b>{len(events)}</b>"]
    rows.append(total)
    headers_items = []
    for s in sizes:
        headers_items.append(size_label(s))
    headers = ["Type", "Breakpoints"] + headers_items + ["Total"]
    return kit.table(headers, rows, numeric=tuple(range(2, len(headers))))


def event_list(events):
    """
    Every simulated event, behind a toggle.

    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]

    :returns: Every simulated event, behind a toggle.
    :rtype: str
    """
    rows = []
    for _, r in events.iterrows():
        inserted = r.get("inserted")
        if pd.isna(inserted):
            inserted = ""
        else:
            inserted = str(inserted)
        rows.append([escape(r["sample"]), escape(r["event"]), escape(TYPE_NAMES.get(r["svtype"], r["svtype"])),
                     escape(size_label(r["size"])), escape(COVERED_NAMES.get(r["covered"], r["covered"])),
                     escape(position(r)), escape(inserted),
                     escape("yes" if str(r.get("in_repeat")) == "True" else "no"),
                     escape(r["status"])])
    table = kit.table(["Sample", "Event", "Type", "Size", "Breakpoints", "Position", "Inserted bases",
                       "In repeat", "Result"], rows)
    return f"<details><summary>Show all {len(events)} simulated events</summary>{table}</details>"


SIMULATION_NOTE = (
    "BAMulator inserted the events into the reads of the original BAMs. All are heterozygous "
    "(one haplotype). Events shorter than a read (15-90 bp) use its small-variant mode; a tandem "
    "duplication is then an insertion of a second copy after the first. Larger deletions, "
    "duplications and inversions (300 bp-20 kb) and translocations use its SV mode. At least one "
    "breakpoint of each event is inside a captured target with depth; for some larger events the "
    "other one is outside the targets, as is common in panels. Each sample is called before and "
    "after the simulation, so calls already in the original BAM are not counted as false.")


# The columns of the calls tab: VCF fields under their own names
CALL_COLUMNS = [
    ("outcome", "Outcome", False), ("CHROM", "CHROM", False), ("POS", "POS", True),
    ("ID", "ID", False), ("ALT", "ALT", False),
    ("FILTER", "FILTER", False), ("SVTYPE", "SVTYPE", False), ("SVLEN", "SVLEN", True),
    ("END", "END", True), ("CIPOS", "CIPOS", False), ("CIEND", "CIEND", False),
    ("IMPRECISE", "IMPRECISE", False), ("CHR2", "CHR2", False), ("POS2", "POS2", True),
    ("HOMLEN", "HOMLEN", True),
    ("SUPPORT", "SUPPORT", True), ("SR", "SR", True), ("SC", "SC", True), ("PE", "PE", True),
    ("AF", "AF", True), ("MASKED", "MASKED", False), ("GT", "GT", False), ("GQ", "GQ", True),
    ("AD", "AD (ref,alt)", False), ("match", "Simulated event", False),
]


def write_report(path, events, others, samples, calls, info, dataset="real"):
    """
    Write the HTML report of one benchmark run. dataset: what the BAMs are, for the text.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path
    :param events: Simulated structural variants and their truth annotations.
    :type events: pandas.DataFrame or sequence[dict]
    :param others: Caller results or unmatched calls used to calculate benchmark metrics.
    :type others: pandas.DataFrame or sequence[dict]
    :param samples: Sample metadata, ordered sample identifiers or sample objects, as
        described above.
    :type samples: pandas.DataFrame or sequence
    :param calls: Caller results or unmatched calls used to calculate benchmark metrics.
    :type calls: pandas.DataFrame or sequence[dict]
    :param info: VCF INFO fields keyed by annotation name.
    :type info: dict
    :param dataset: Benchmark dataset, experiment or output directory, as named. Defaults to
        ``'real'``.
    :type dataset: str or pathlib.Path

    :returns: None.
    :rtype: None
    """
    events = events.copy()
    others = others.copy()
    events["status"] = events["status"].fillna("no candidate")
    for column in ("vaf", "support", "split_reads", "pairs", "cut1_error", "cut2_error"):
        if column not in events:
            events[column] = None

    design = [
        kit.section("Samples used", f"{len(samples)} {escape(dataset)} BAMs.",
                    samples_table(samples, events)),
        kit.section("Simulated variants", SIMULATION_NOTE, design_table(events) + event_list(events)),
    ]
    performance = [
        headline(events, others),
        kit.section("Sensitivity, precision and F1", "", metrics_table(events, others)),
        kit.section("Found, by type and size",
                    "Share of the events found, by size, one panel per type. The solid line and its "
                    "area are the events with both breakpoints in the targets, the light band their "
                    "95% interval; the dashed line those with one breakpoint outside. Hover over a "
                    "point for the counts.", sensitivity_by_size(events)),
        kit.section("What happened to each event",
                    "For each size, the share of events found with an exact junction, found only "
                    "approximately, called but filtered or as another type, or not called at all.",
                    outcomes_by_size(events)),
        kit.section("Every cell", "Found of total for each type, size and breakpoint coverage. "
                    "Hover over a cell to see what was missed.", detection_grid(events)),
    ]
    evidence = [
        kit.section("Altered fraction of the reads",
                    "One dot per event found; the bar is the median. Heterozygous events should be "
                    "near 50%, or lower when one breakpoint is outside the targets, as its altered "
                    "reads come from one side only.", vaf_by_size(events)),
        kit.section("Supporting fragments",
                    "Fragments that support each event found (split reads, soft clips, pairs and "
                    "indels, each fragment once).", support_by_size(events)),
        kit.section("Split reads and pairs",
                    "Median evidence of the events found, by type. Small events have no "
                    "discordant pairs: their reads span the whole event.", evidence_mix(events)),
        kit.section("Breakpoint accuracy",
                    "Distance from the called breakpoints to the true ones (the larger of the two).",
                    cut_accuracy(events)),
        kit.section("Genotypes of the events found",
                    "Every simulated event is heterozygous, so 0/1 is right.", genotype_table(events)),
    ]
    errors = [
        kit.section("Missed events", "", missed_table(events)),
        kit.section("False calls",
                    "Passing calls that do not match a simulated event. \"Already before injection\" "
                    "means the original BAM gives the same call: an artefact or a real variant.",
                    false_calls(others, events)),
        kit.section("MASKED flag",
                    "Calls with a breakpoint in a GIAB difficult region get the MASKED flag. It is a "
                    "warning, not a filter: a false call is more likely to carry it, but so are many "
                    "true events.", masked_chart(events, others)),
        kit.section("Per sample", "", sample_table(events, others)),
    ]
    run_parts = []
    for c in CAVEATS:
        run_parts.append(f"<li>{escape(c)}</li>")
    run = [
        kit.section("Settings", "", settings_list(info)),
        kit.section("Read these numbers with care", "",
                    f'<ul>{"".join(run_parts)}</ul>'),
    ]
    calls_tab = kit.section(
        "Calls of the simulated BAMs",
        "Every record of the grapes_sv2 VCF of each sample, after the simulation. Outcome: TP, a "
        "passing call that found a simulated event; FP, a passing call that matches none and was "
        "not in the original BAM; Pre-existing, a passing call already in the original BAM (not "
        "counted); Filtered, a call that does not pass (not counted). Breakend pairs "
        "(translocations, inversions) have two records.",
        kit.calls_browser(CALL_COLUMNS, calls))

    subtitle = (f'{info.get("Caller version", "grapes_sv2")} · {len(samples)} samples · '
                f'{len(events)} simulated events · {datetime.date.today().isoformat()}')
    page = kit.page("SV Benchmark Report", "Breakpoint SV benchmark", subtitle,
                    [("Samples & design", "".join(design)),
                     ("Performance", "".join(performance)),
                     ("Evidence & genotypes", "".join(evidence)),
                     ("Errors", "".join(errors)),
                     ("Calls (VCF)", calls_tab),
                     ("Run", "".join(run))])
    with open(path, "w") as handle:
        handle.write(page)
