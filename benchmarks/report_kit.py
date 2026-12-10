"""Shared pieces of the benchmark HTML reports: page, tiles, tables and SVG charts.

The pages are self-contained: no scripts, styles or fonts from the network.
Charts are inline SVG, coloured through CSS variables, so the light and dark
themes change in one place (STYLE). Every mark with data-tip shows a tooltip.

Colours (validated with the dataviz palette checks, light and dark):
  - variant types: DEL, DUP, INV take the first three categorical slots
  - outcomes: found (dark blue), found but imprecise (light blue), called but
    filtered or of another type (yellow), nothing found (neutral grey)
"""

import html
import json
import math

# CSS variables of each variant type and outcome
TYPE_COLOURS = {"DEL": "var(--type-del)", "DUP": "var(--type-dup)", "INV": "var(--type-inv)",
                "BND": "var(--type-bnd)", "DEL_INV": "var(--type-delinv)"}
OUTCOME_COLOURS = {"found": "var(--found)", "imprecise": "var(--imprecise)",
                   "called": "var(--called)", "none": "var(--none)"}

# Chart geometry, in SVG units (the SVG scales to its box)
WIDTH = 560
LEFT = 48
RIGHT = 92      # room for direct labels
TOP = 14
BOTTOM = 44


def escape(value):
    """
    Escape a report value for safe inclusion in HTML text.

    :param value: Value to inspect, convert or format.
    :type value: object

    :returns: Escape a report value for safe inclusion in HTML text.
    :rtype: str
    """
    return html.escape(str(value))


# ---------------------------------------------------------------------------
# Numbers
# ---------------------------------------------------------------------------

def wilson(found, total, z=1.96):
    """
    Proportion and 95% Wilson interval, as fractions.

    :param found: Number of successful or selected observations.
    :type found: int
    :param total: Total number of observations in the denominator.
    :type total: int
    :param z: Normal critical value used for the confidence interval. Defaults to ``1.96``.
    :type z: float

    :returns: Proportion and 95% Wilson interval, as fractions.
    :rtype: tuple[float, float, float] or tuple[None, None, None]
    """
    if total == 0:
        return None, None, None
    p = found / total
    centre = (p + z * z / (2 * total)) / (1 + z * z / total)
    half = z * math.sqrt(p * (1 - p) / total + z * z / (4 * total * total)) / (1 + z * z / total)
    return p, max(0.0, centre - half), min(1.0, centre + half)


def percent(part, whole):
    """
    A percentage with one decimal, so that 231 of 232 does not read as 100%.

    :param part: Number of successful or selected observations.
    :type part: int
    :param whole: Total number of observations in the denominator.
    :type whole: int

    :returns: A percentage with one decimal, so that 231 of 232 does not read as 100%.
    :rtype: str
    """
    if whole == 0:
        return "–"
    if part == whole or part == 0:
        return f"{100 * part / whole:.0f}%"
    return f"{100 * part / whole:.1f}%"


# ---------------------------------------------------------------------------
# Page pieces
# ---------------------------------------------------------------------------

def tile(label, value, detail):
    """
    Render one headline metric with its label and explanatory detail.

    :param label: Text included in the returned label or report.
    :type label: str
    :param value: Value to inspect, convert or format.
    :type value: object
    :param detail: Text included in the returned label or report.
    :type detail: str

    :returns: Rendered one headline metric with its label and explanatory detail.
    :rtype: str
    """
    return (f'<div class="tile"><div class="tile-label">{escape(label)}</div>'
            f'<div class="tile-value">{escape(value)}</div>'
            f'<div class="tile-detail">{escape(detail)}</div></div>')


def tiles(items):
    """
    Render a row of headline metric tiles.

    :param items: Items to render, partition or sample, in their original order.
    :type items: sequence

    :returns: Rendered a row of headline metric tiles.
    :rtype: str
    """
    return f'<div class="tiles">{"".join(items)}</div>'


def table(headers, rows, numeric=(), tall=False):
    """
    An HTML table. Cells are HTML already. Columns in numeric are right-aligned.
    A tall table scrolls inside its box, with the header in view.

    :param headers: Column labels displayed in the HTML table.
    :type headers: sequence[str]
    :param rows: Input records in the order used by the operation.
    :type rows: sequence
    :param numeric: Indices of columns displayed with numeric alignment. Defaults to ``()``.
    :type numeric: sequence[int]
    :param tall: Place a long table in a scrolling container. Defaults to ``False``.
    :type tall: bool

    :returns: An HTML table. Cells are HTML already. Columns in numeric are right-aligned. A
        tall table scrolls inside its box, with the header in view.
    :rtype: str
    """
    head_parts = []
    for i, h in enumerate(headers):
        head_parts.append(f'<th class="{"num" if i in numeric else ""}">{escape(h)}</th>')
    head = "".join(head_parts)
    body = []
    for row in rows:
        cells_parts = []
        for i, cell in enumerate(row):
            cells_parts.append(f'<td class="{"num" if i in numeric else ""}">{cell}</td>')
        cells = "".join(cells_parts)
        body.append(f"<tr>{cells}</tr>")
    if not body:
        body.append(f'<tr><td colspan="{len(headers)}" class="empty">None</td></tr>')
    if tall:
        box = "scroll calls short"
    else:
        box = "scroll"
    return (f'<div class="{box}"><table><thead><tr>{head}</tr></thead>'
            f'<tbody>{"".join(body)}</tbody></table></div>')


def section(title, note, content):
    """
    Render a titled report section with an optional explanatory note.

    :param title: Text included in the returned label or report.
    :type title: str
    :param note: Text included in the returned label or report.
    :type note: str
    :param content: Text included in the returned label or report.
    :type content: str

    :returns: Rendered a titled report section with an optional explanatory note.
    :rtype: str
    """
    if note:
        text = f'<p class="note">{escape(note)}</p>'
    else:
        text = ""
    return f"<section><h2>{escape(title)}</h2>{text}{content}</section>"


def part(title):
    """
    A heading that starts a part of a tab: Samples, Simulated variants, Results.

    :param title: Text included in the returned label or report.
    :type title: str

    :returns: A heading that starts a part of a tab: Samples, Simulated variants, Results.
    :rtype: str
    """
    return f'<h2 class="part">{escape(title)}</h2>'


def legend(items):
    """
    items: (label, colour). Shown above the charts it explains.

    :param items: Items to render, partition or sample, in their original order.
    :type items: sequence

    :returns: Items: (label, colour). Shown above the charts it explains.
    :rtype: str
    """
    keys_parts = []
    for label, colour in items:
        keys_parts.append((f'<span class="key"><span class="swatch" style="background:{colour}"></span>'
            f'{escape(label)}</span>'))
    keys = "".join(keys_parts)
    return f'<div class="legend">{keys}</div>'


def panels(charts):
    """
    Small multiples: charts is a list of (title, svg).

    :param charts: Chart titles and rendered SVG fragments for report panels.
    :type charts: sequence[tuple]

    :returns: Small multiples: charts is a list of (title, svg).
    :rtype: str
    """
    cells_parts = []
    for title, svg in charts:
        cells_parts.append(f'<figure><figcaption>{escape(title)}</figcaption>{svg}</figure>')
    cells = "".join(cells_parts)
    return f'<div class="panels">{cells}</div>'


# ---------------------------------------------------------------------------
# Chart helpers
# ---------------------------------------------------------------------------

def svg_element(height, label, parts):
    """
    Wrap drawing fragments in an accessible SVG element.

    :param height: Plot or report element dimensions in pixels.
    :type height: int
    :param label: Text included in the returned label or report.
    :type label: str
    :param parts: Mutable SVG or HTML fragments accumulated while rendering.
    :type parts: list[str]

    :returns: Wrap drawing fragments in an accessible SVG element.
    :rtype: str
    """
    return (f'<svg viewBox="0 0 {WIDTH} {height}" role="img" aria-label="{escape(label)}">{"".join(parts)}</svg>')


def x_positions(count):
    """
    Evenly spaced category centres inside the plot.

    :param count: Number of components, observations or items selected by the operation.
    :type count: int

    :returns: Evenly spaced category centres inside the plot.
    :rtype: list
    """
    plot = WIDTH - LEFT - RIGHT
    if count == 1:
        return [LEFT + plot / 2]
    step = plot / (count - 1)
    result = []
    for i in range(count):
        result.append(LEFT + i * step)
    return result


def y_axis(parts, height, y_min, y_max, ticks, formatter, label):
    """
    Gridlines, tick labels and the y label. Returns the function value -> y.

    :param parts: Mutable SVG or HTML fragments accumulated while rendering.
    :type parts: list[str]
    :param height: Plot or report element dimensions in pixels.
    :type height: int
    :param y_min: Displayed lower or upper axis bound.
    :type y_min: float
    :param y_max: Displayed lower or upper axis bound.
    :type y_max: float
    :param ticks: Axis tick positions.
    :type ticks: sequence[float]
    :param formatter: Callable used to evaluate values or format labels.
    :type formatter: callable
    :param label: Text included in the returned label or report.
    :type label: str

    :returns: Gridlines, tick labels and the y label. Returns the function value -> y.
    :rtype: callable
    """
    bottom = height - BOTTOM

    def to_y(value):
        """
        Convert a data value to its vertical SVG coordinate.

        :param value: Value to inspect, convert or format.
        :type value: object

        :returns: Convert a data value to its vertical SVG coordinate.
        :rtype: float
        """
        return bottom - (value - y_min) / (y_max - y_min) * (bottom - TOP)

    for tick in ticks:
        y = to_y(tick)
        parts.append(f'<line class="gridline" x1="{LEFT}" y1="{y:.1f}" x2="{WIDTH - RIGHT + 8}" '
                     f'y2="{y:.1f}"/>')
        parts.append(f'<text class="tick" x="{LEFT - 8}" y="{y + 4:.1f}" text-anchor="end">'
                     f'{escape(formatter(tick))}</text>')
    if label:
        parts.append(f'<text class="axis-label" x="12" y="{(TOP + bottom) / 2:.1f}" '
                     f'transform="rotate(-90 12 {(TOP + bottom) / 2:.1f})" text-anchor="middle">'
                     f'{escape(label)}</text>')
    return to_y


def x_labels(parts, height, xs, categories, label):
    """
    Append category tick labels and the horizontal axis label to an SVG.

    :param parts: Mutable SVG or HTML fragments accumulated while rendering.
    :type parts: list[str]
    :param height: Plot or report element dimensions in pixels.
    :type height: int
    :param xs: Horizontal category positions inside the plot.
    :type xs: sequence[float]
    :param categories: Labels displayed along the category axis.
    :type categories: sequence[str]
    :param label: Text included in the returned label or report.
    :type label: str

    :returns: None.
    :rtype: None
    """
    bottom = height - BOTTOM
    parts.append(f'<line class="axis" x1="{LEFT}" y1="{bottom}" x2="{WIDTH - RIGHT + 8}" y2="{bottom}"/>')
    for x, category in zip(xs, categories):
        parts.append(f'<text class="tick" x="{x:.1f}" y="{bottom + 16}" text-anchor="middle">'
                     f'{escape(category)}</text>')
    if label:
        parts.append(f'<text class="axis-label" x="{(LEFT + WIDTH - RIGHT) / 2:.1f}" '
                     f'y="{height - 6}" text-anchor="middle">{escape(label)}</text>')


def line_segments(points):
    """
    Split a list with None gaps into runs of (index, point).

    :param points: Chart points with values, colours and tooltip annotations.
    :type points: sequence

    :returns: Split a list with None gaps into runs of (index, point).
    :rtype: list
    """
    runs = []
    current = []
    for index, point in enumerate(points):
        if point is None:
            if current:
                runs.append(current)
            current = []
        else:
            current.append((index, point))
    if current:
        runs.append(current)
    return runs


def spread_labels(labels, gap=15):
    """
    Move direct labels apart vertically. labels: [y, text, colour]; sorted in place.

    :param labels: Region, sample or category labels aligned with the associated values.
    :type labels: sequence[str]
    :param gap: Minimum separation between adjacent report labels, in pixels. Defaults to
        ``15``.
    :type gap: float

    :returns: Move direct labels apart vertically. labels: [y, text, colour]; sorted in
        place.
    :rtype: sequence[str]
    """
    labels.sort(key=lambda item: item[0])
    for i in range(1, len(labels)):
        if labels[i][0] - labels[i - 1][0] < gap:
            labels[i][0] = labels[i - 1][0] + gap
    return labels


def percent_tick(value):
    """
    Format a percentage-axis tick label.

    :param value: Value to inspect, convert or format.
    :type value: object

    :returns: Format a percentage-axis tick label.
    :rtype: str
    """
    return f"{value:.0f}%"


# ---------------------------------------------------------------------------
# Charts
# ---------------------------------------------------------------------------

def area_chart(categories, series, y_label="Found", x_label="", height=270):
    """
    A rate (0-100%) by category, one filled area per series, with its 95% band.
    series: dicts with name, colour and points; each point is None or a dict
    with p, lo, hi (fractions) and tip. A series with dashed=True is drawn as a
    dashed line only, without area or band, so that two series stay readable.

    :param categories: Labels displayed along the category axis.
    :type categories: sequence[str]
    :param series: Named chart series containing colours, values and optional confidence
        intervals.
    :type series: sequence[dict]
    :param y_label: Label displayed beside the corresponding chart axis. Defaults to
        ``'Found'``.
    :type y_label: str
    :param x_label: Label displayed beside the corresponding chart axis. Defaults to ``''``.
    :type x_label: str
    :param height: Plot or report element dimensions in pixels. Defaults to ``270``.
    :type height: int

    :returns: A rate (0-100%) by category, one filled area per series, with its 95% band.
        series: dicts with name, colour and points; each point is None or a dict with p, lo,
        hi (fractions) and tip. A series with dashed=True is drawn as a dashed line only,
        without area or band, so that two series stay readable.
    :rtype: str
    """
    parts = []
    to_y = y_axis(parts, height, 0, 100, [0, 25, 50, 75, 100], percent_tick, y_label)
    xs = x_positions(len(categories))
    x_labels(parts, height, xs, categories, x_label)
    bottom = height - BOTTOM

    labels = []
    for item in series:
        colour = item["colour"]
        for run in line_segments(item["points"]):
            top = []
            for i, p in run:
                top.append((xs[i], to_y(100 * p["p"])))
            high = [(xs[i], to_y(100 * p["hi"])) for i, p in run]
            low = [(xs[i], to_y(100 * p["lo"])) for i, p in run]
            dashed = item.get("dashed", False)
            if len(run) > 1 and not dashed:
                area = top + [(top[-1][0], bottom), (top[0][0], bottom)]
                band = high + list(reversed(low))
                parts.append(f'<polygon class="area" style="fill:{colour}" points="{point_marks(area)}"/>')
                parts.append(f'<polygon class="band" style="fill:{colour}" points="{point_marks(band)}"/>')
            if len(run) > 1:
                if dashed:
                    line_class = "line dashed"
                else:
                    line_class = "line"
                parts.append(f'<polyline class="{line_class}" style="stroke:{colour}" '
                             f'points="{point_marks(top)}"/>')
            for (x, y), (_, point) in zip(top, run):
                parts.append(f'<circle class="marker" cx="{x:.1f}" cy="{y:.1f}" r="4.5" '
                             f'style="fill:{colour}" data-tip="{escape(point["tip"])}" tabindex="0"/>')
        last = [p for p in item["points"] if p is not None]
        if last:
            index_candidates = []
            for i, p in enumerate(item["points"]):
                if p is not None:
                    index_candidates.append(i)
            index = max(index_candidates)
            labels.append([to_y(100 * last[-1]["p"]), item["name"], colour, xs[index]])

    for y, name, colour, x in spread_labels(labels):
        dash_class = "label-dash"
        checks = []
        for s in series:
            checks.append(s.get("dashed") and s["name"] == name)
        if any(checks):
            dash_class += " dashed"
        parts.append(f'<line class="{dash_class}" style="stroke:{colour}" x1="{x + 8:.1f}" '
                     f'y1="{y:.1f}" x2="{x + 18:.1f}" y2="{y:.1f}"/>')
        parts.append(f'<text class="direct" x="{x + 22:.1f}" y="{y + 4:.1f}">{escape(name)}</text>')
    return svg_element(height, y_label, parts)


def stacked_area(categories, layers, totals, height=250, x_label=""):
    """
    What happened to the events of each category, as shares stacked to 100%.
    layers: dicts with name, colour and counts (one per category), bottom first.

    :param categories: Labels displayed along the category axis.
    :type categories: sequence[str]
    :param layers: Named chart series containing colours, values and optional confidence
        intervals.
    :type layers: sequence[dict]
    :param totals: Number of truth events contributing to each category.
    :type totals: sequence[int]
    :param height: Plot or report element dimensions in pixels. Defaults to ``250``.
    :type height: int
    :param x_label: Label displayed beside the corresponding chart axis. Defaults to ``''``.
    :type x_label: str

    :returns: What happened to the events of each category, as shares stacked to 100%.
        layers: dicts with name, colour and counts (one per category), bottom first.
    :rtype: str
    """
    parts = []
    to_y = y_axis(parts, height, 0, 100, [0, 25, 50, 75, 100], percent_tick, "Events")
    xs = x_positions(len(categories))
    x_labels(parts, height, xs, categories, x_label)

    base = [0.0] * len(categories)
    for layer in layers:
        top = []
        for i, count in enumerate(layer["counts"]):
            if totals[i]:
                share = 100 * count / totals[i]
            else:
                share = 0
            top.append(base[i] + share)
        upper = [(xs[i], to_y(top[i])) for i in range(len(xs))]
        lower = [(xs[i], to_y(base[i])) for i in reversed(range(len(xs)))]
        if len(xs) == 1:
            # A single category: a bar instead of an area
            x = xs[0]
            upper = [(x - 30, to_y(top[0])), (x + 30, to_y(top[0]))]
            lower = [(x + 30, to_y(base[0])), (x - 30, to_y(base[0]))]
        parts.append(f'<polygon class="stack" style="fill:{layer["colour"]}" '
                     f'points="{point_marks(upper + lower)}"/>')
        base = top

    # One hover zone per category with its whole breakdown
    plot = WIDTH - LEFT - RIGHT
    zone = plot / max(len(xs) - 1, 1)
    for i, (x, category) in enumerate(zip(xs, categories)):
        lines = [f'{category}: {totals[i]} events']
        for layer in layers:
            count = layer["counts"][i]
            if count:
                lines.append(f'{layer["name"]}: {count} ({percent(count, totals[i])})')
        parts.append(f'<rect class="zone" x="{x - zone / 2:.1f}" y="{TOP}" width="{zone:.1f}" '
                     f'height="{height - BOTTOM - TOP}" data-tip="{escape(" · ".join(lines))}" '
                     f'tabindex="0"/>')
    return svg_element(height, "Outcome of the events", parts)


def strip_chart(categories, series, y_min, y_max, ticks, y_label, formatter=None,
                references=(), height=270):
    """
    One dot per value, grouped by category and series, with the median as a bar.
    series: dicts with name, colour and points: (category index, value, tip).
    references: (value, label) horizontal lines, such as an expected value.

    :param categories: Labels displayed along the category axis.
    :type categories: sequence[str]
    :param series: Named chart series containing colours, values and optional confidence
        intervals.
    :type series: sequence[dict]
    :param y_min: Displayed lower or upper axis bound.
    :type y_min: float
    :param y_max: Displayed lower or upper axis bound.
    :type y_max: float
    :param ticks: Axis tick positions.
    :type ticks: sequence[float]
    :param y_label: Label displayed beside the corresponding chart axis.
    :type y_label: str
    :param formatter: Callable used to evaluate values or format labels. Defaults to
        ``None``.
    :type formatter: callable or None
    :param references: Selected reference columns or reference data; see the function's
        matrix layout. Defaults to ``()``.
    :type references: sequence or numpy.ndarray
    :param height: Plot or report element dimensions in pixels. Defaults to ``270``.
    :type height: int

    :returns: One dot per value, grouped by category and series, with the median as a bar.
        series: dicts with name, colour and points: (category index, value, tip).
        references: (value, label) horizontal lines, such as an expected value.
    :rtype: str
    """
    formatter = formatter or (lambda value: f"{value:g}")
    parts = []
    to_y = y_axis(parts, height, y_min, y_max, ticks, formatter, y_label)
    xs = x_positions(len(categories))
    x_labels(parts, height, xs, categories, "")

    for value, label in references:
        y = to_y(value)
        parts.append(f'<line class="reference" x1="{LEFT}" y1="{y:.1f}" x2="{WIDTH - RIGHT + 8}" '
                     f'y2="{y:.1f}"/>')
        # In the right margin, so that it never covers the dots
        parts.append(f'<text class="direct" x="{WIDTH - RIGHT + 14}" y="{y + 4:.1f}">'
                     f'{escape(label)}</text>')

    if len(categories) > 1:
        spacing = (WIDTH - LEFT - RIGHT) / max(len(categories) - 1, 1)
    else:
        spacing = 60
    band = min(spacing * 0.7, 60)
    count = len(series)
    for s, item in enumerate(series):
        offset = (s - (count - 1) / 2) * band / max(count, 1)
        by_category = {}
        for index, (category, value, tip) in enumerate(item["points"]):
            value = min(max(value, y_min), y_max)
            by_category.setdefault(category, []).append(value)
            # Deterministic jitter, so the page is the same every time
            jitter = ((index * 7919) % 100 / 100 - 0.5) * band / max(count, 1) * 0.7
            x = xs[category] + offset + jitter
            parts.append(f'<circle class="dot" cx="{x:.1f}" cy="{to_y(value):.1f}" r="3.2" '
                         f'style="fill:{item["colour"]}" data-tip="{escape(tip)}" tabindex="0"/>')
        for category, values in by_category.items():
            values.sort()
            median = values[len(values) // 2]
            x = xs[category] + offset
            half = band / max(count, 1) * 0.45
            parts.append(f'<line class="median" x1="{x - half:.1f}" y1="{to_y(median):.1f}" '
                         f'x2="{x + half:.1f}" y2="{to_y(median):.1f}"/>')
    return svg_element(height, y_label, parts)


def scatter(points, x_min, x_max, x_ticks, x_label, y_min, y_max, y_ticks, y_label,
            x_format=None, y_format=None, height=280):
    """
    points: (x, y, colour, tip).

    :param points: Chart points with values, colours and tooltip annotations.
    :type points: sequence
    :param x_min: Displayed lower or upper axis bound.
    :type x_min: float
    :param x_max: Displayed lower or upper axis bound.
    :type x_max: float
    :param x_ticks: Axis tick positions.
    :type x_ticks: sequence[float]
    :param x_label: Label displayed beside the corresponding chart axis.
    :type x_label: str
    :param y_min: Displayed lower or upper axis bound.
    :type y_min: float
    :param y_max: Displayed lower or upper axis bound.
    :type y_max: float
    :param y_ticks: Axis tick positions.
    :type y_ticks: sequence[float]
    :param y_label: Label displayed beside the corresponding chart axis.
    :type y_label: str
    :param x_format: Callable used to evaluate values or format labels. Defaults to
        ``None``.
    :type x_format: callable or None
    :param y_format: Callable used to evaluate values or format labels. Defaults to
        ``None``.
    :type y_format: callable or None
    :param height: Plot or report element dimensions in pixels. Defaults to ``280``.
    :type height: int

    :returns: Points: (x, y, colour, tip).
    :rtype: str
    """
    x_format = x_format or (lambda value: f"{value:g}")
    parts = []
    to_y = y_axis(parts, height, y_min, y_max, y_ticks, y_format or (lambda v: f"{v:g}"), y_label)
    bottom = height - BOTTOM

    def to_x(value):
        """
        Convert a data value to its horizontal SVG coordinate.

        :param value: Value to inspect, convert or format.
        :type value: object

        :returns: Convert a data value to its horizontal SVG coordinate.
        :rtype: float
        """
        return LEFT + (value - x_min) / (x_max - x_min) * (WIDTH - LEFT - RIGHT)

    parts.append(f'<line class="axis" x1="{LEFT}" y1="{bottom}" x2="{WIDTH - RIGHT + 8}" y2="{bottom}"/>')
    for tick in x_ticks:
        parts.append(f'<text class="tick" x="{to_x(tick):.1f}" y="{bottom + 16}" text-anchor="middle">'
                     f'{escape(x_format(tick))}</text>')
    parts.append(f'<text class="axis-label" x="{(LEFT + WIDTH - RIGHT) / 2:.1f}" y="{height - 6}" '
                 f'text-anchor="middle">{escape(x_label)}</text>')
    for x, y, colour, tip in points:
        x = min(max(x, x_min), x_max)
        y = min(max(y, y_min), y_max)
        parts.append(f'<circle class="dot" cx="{to_x(x):.1f}" cy="{to_y(y):.1f}" r="4.5" '
                     f'style="fill:{colour}" data-tip="{escape(tip)}" tabindex="0"/>')
    return svg_element(height, y_label, parts)


def bar_rows(rows, x_label, row_height=26, label_width=120):
    """
    Horizontal bars, stacked by segment. rows: (label, segments, total text);
    segments: (value, colour, tip). The longest row fills the plot.

    :param rows: Input records in the order used by the operation.
    :type rows: sequence
    :param x_label: Label displayed beside the corresponding chart axis.
    :type x_label: str
    :param row_height: Plot or report element dimensions in pixels. Defaults to ``26``.
    :type row_height: int
    :param label_width: Plot or report element dimensions in pixels. Defaults to ``120``.
    :type label_width: int

    :returns: Horizontal bars, stacked by segment. rows: (label, segments, total text);
        segments: (value, colour, tip). The longest row fills the plot.
    :rtype: str
    """
    largest = max([sum(v for v, _, _ in segments) for _, segments, _ in rows] + [1])
    plot = WIDTH - label_width - 130
    height = len(rows) * row_height + 48
    axis_y = len(rows) * row_height + 8
    parts = []
    for tick in nice_ticks(largest):
        x = label_width + plot * tick / largest
        parts.append(f'<line class="gridline" x1="{x:.1f}" y1="4" x2="{x:.1f}" y2="{axis_y}"/>')
        parts.append(f'<text class="tick" x="{x:.1f}" y="{axis_y + 14}" text-anchor="middle">{tick:g}</text>')
    parts.append(f'<text class="axis-label" x="{label_width + plot / 2:.1f}" y="{height - 4}" '
                 f'text-anchor="middle">{escape(x_label)}</text>')
    for r, (label, segments, total) in enumerate(rows):
        y = 6 + r * row_height
        parts.append(f'<text class="label" x="{label_width - 8}" y="{y + row_height / 2 + 2:.1f}" '
                     f'text-anchor="end">{escape(label)}</text>')
        x = label_width
        for value, colour, tip in segments:
            if value <= 0:
                continue
            length = plot * value / largest
            parts.append(f'<rect class="bar" x="{x:.1f}" y="{y + 3}" width="{max(length - 2, 1):.1f}" '
                         f'height="{row_height - 8}" rx="3" style="fill:{colour}" '
                         f'data-tip="{escape(tip)}" tabindex="0"/>')
            x += length
        parts.append(f'<text class="value" x="{x + 6:.1f}" y="{y + row_height / 2 + 2:.1f}">'
                     f'{escape(total)}</text>')
    return (f'<svg class="bars" viewBox="0 0 {WIDTH} {height}" role="img" '
            f'aria-label="{escape(x_label)}">' + "".join(parts) + "</svg>")


def nice_ticks(largest):
    """
    About five round ticks from 0 to largest.

    :param largest: Largest value that the generated ticks must cover.
    :type largest: float

    :returns: About five round ticks from 0 to largest.
    :rtype: list
    """
    raw = largest / 5
    if raw > 0:
        magnitude = 10 ** math.floor(math.log10(raw))
    else:
        magnitude = 1
    step_candidates = []
    for m in (1, 2, 5, 10):
        if m * magnitude >= raw:
            step_candidates.append(m * magnitude)
    step = min((step_candidates), default=magnitude)
    ticks = []
    value = 0
    while value <= largest + 1e-9:
        ticks.append(value)
        value += step
    return ticks


def point_marks(pairs):
    """
    Render detected-event counts as compact category annotations.

    :param pairs: Sample pairs or value pairs used by the calculation.
    :type pairs: sequence[tuple]

    :returns: Rendered detected-event counts as compact category annotations.
    :rtype: str
    """
    parts = []
    for x, y in pairs:
        parts.append(f"{x:.1f},{y:.1f}")
    return " ".join(parts)


# ---------------------------------------------------------------------------
# Calls table: every VCF record, one sample at a time
# ---------------------------------------------------------------------------

def json_value(value):
    """
    A value that JSON can hold: missing numbers (NaN) become empty, numpy numbers plain.

    :param value: Value to inspect, convert or format.
    :type value: object

    :returns: A value that JSON can hold: missing numbers (NaN) become empty, numpy numbers
        plain.
    :rtype: object
    """
    if value is None:
        return None
    if hasattr(value, "item"):
        value = value.item()
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def calls_browser(columns, rows_by_sample, note=""):
    """
    A table of calls with a sample selector, a PASS-only switch and a search box.
    columns: (key, label, numeric); rows_by_sample: {sample: [dict per call]}.
    The rows are embedded as JSON and drawn by the page script, so that thousands
    of records stay light. A row passes if its FILTER (or filter) is "PASS".

    :param columns: Column names to select, in output order.
    :type columns: sequence[str]
    :param rows_by_sample: Report call records grouped by sample identifier.
    :type rows_by_sample: dict[str, list[dict]]
    :param note: Text included in the returned label or report. Defaults to ``''``.
    :type note: str

    :returns: A table of calls with a sample selector, a PASS-only switch and a search box.
        columns: (key, label, numeric); rows_by_sample: {sample: [dict per call]}. The rows
        are embedded as JSON and drawn by the page script, so that thousands of records stay
        light. A row passes if its FILTER (or filter) is "PASS".
    :rtype: str
    """
    rows_by_sample = {sample: [{key: json_value(value) for key, value in row.items()} for row in rows]
                      for sample, rows in rows_by_sample.items()}
    samples = list(rows_by_sample)
    options_parts = []
    for sample in samples:
        options_parts.append((f'<option value="{escape(sample)}">{escape(sample)} '
            f'({len(rows_by_sample[sample])} calls)</option>'))
    options = "".join(options_parts)
    data_items = []
    for k, l, n in columns:
        data_items.append({"key": k, "label": l, "numeric": n})
    data = {"columns": data_items,
            "rows": rows_by_sample}
    text = json.dumps(data, default=str).replace("</", "<\\/")
    if note:
        intro = f'<p class="note">{escape(note)}</p>'
    else:
        intro = ""
    return (f'{intro}<div class="controls">'
            f'<label>Sample <select id="calls-sample">{options}</select></label>'
            '<label><input type="checkbox" id="calls-pass" checked> PASS only</label>'
            '<label>Search <input type="search" id="calls-search" '
            'placeholder="position, type, filter..."></label>'
            '<span id="calls-count" class="note"></span></div>'
            '<div class="scroll calls"><table id="calls-table"><thead></thead><tbody></tbody>'
            f'</table></div><script type="application/json" id="calls-data">{text}</script>')


# ---------------------------------------------------------------------------
# Page
# ---------------------------------------------------------------------------

LIGHT = """
  color-scheme: light;
  --page: #f9f9f9; --surface: #ffffff; --ink: #191919; --ink2: #666666;
  --grid: #e7e7e7; --axis: #c2c2c2; --border: rgba(11,11,11,0.10); --blank: #f2f2f2;
  --type-del: #257de0; --type-dup: #f47230; --type-inv: #00b894; --type-bnd: #6a4ce2;
  --type-delinv: #b8327a;
  --found: #1757ac; --imprecise: #84b9f3; --called: #f2a600; --none: #d6d6d6;
  --hero-1: #0f4a96; --hero-2: #257de0; --shadow: 0 1px 3px rgba(11,11,11,0.06);
"""
DARK = """
  color-scheme: dark;
  --page: #0b0b0b; --surface: #191919; --ink: #efefef; --ink2: #9c9c9c;
  --grid: #303030; --axis: #474747; --border: rgba(255,255,255,0.10); --blank: #222222;
  --type-del: #338ced; --type-dup: #e76624; --type-inv: #00a888; --type-bnd: #9887ef;
  --type-delinv: #b94a8f;
  --found: #519ced; --imprecise: #1b64be; --called: #d28e05; --none: #474747;
  --hero-1: #0e3d7e; --hero-2: #1b64be; --shadow: 0 1px 3px rgba(0,0,0,0.4);
"""

STYLE = (":root {" + LIGHT + "}\n"
         "@media (prefers-color-scheme: dark) { :root:not([data-theme=\"light\"]) {" + DARK + "} }\n"
         ":root[data-theme=\"dark\"] {" + DARK + "}\n" + """
* { box-sizing: border-box; }
body { margin: 0; background: var(--page); color: var(--ink);
       font: 15px/1.5 system-ui, -apple-system, "Segoe UI", sans-serif; }
main { max-width: 1480px; margin: 0 auto; padding: 24px 24px 64px; }
@media (max-width: 600px) { main { padding: 16px 16px 48px; } }
.hero { background: linear-gradient(120deg, var(--hero-1), var(--hero-2)); color: #ffffff;
        border-radius: 16px; padding: 28px 32px; margin-bottom: 8px; }
.hero h1 { color: #ffffff; font-size: 32px; margin: 0 0 6px; letter-spacing: -0.01em; }
.hero .subtitle { color: rgba(255,255,255,0.85); margin: 0; }
h1 { font-size: 28px; margin: 0 0 4px; }
h2 { font-size: 19px; margin: 0 0 4px; }
.subtitle, .note, .sub, .tile-label, .tile-detail, dt, .key, figcaption { color: var(--ink2); }
.subtitle { margin: 0 0 24px; }
section { background: var(--surface); border: 1px solid var(--border); border-radius: 14px;
          padding: 24px 28px; margin: 16px 0; box-shadow: var(--shadow); }
@media (max-width: 600px) { section { padding: 18px 16px; } }
.note { margin: 0 0 14px; font-size: 14px; max-width: 80ch; }
.tiles { display: grid; grid-template-columns: repeat(auto-fit, minmax(230px, 1fr)); gap: 16px;
         margin: 16px 0; }
.tile { background: var(--surface); border: 1px solid var(--border); border-radius: 14px;
        padding: 18px 20px; box-shadow: var(--shadow); border-top: 4px solid var(--found); }
.tile-label { font-size: 13px; text-transform: uppercase; letter-spacing: 0.04em; }
.tile-value { font-size: 36px; font-weight: 650; margin: 4px 0; letter-spacing: -0.02em; }
.tile-detail { font-size: 13px; }
.panels { display: grid; grid-template-columns: repeat(auto-fit, minmax(420px, 1fr)); gap: 12px 32px; }
figure { margin: 0; }
figcaption { font-size: 13px; font-weight: 500; margin: 6px 0 0 4px; }
.scroll { overflow-x: auto; }
table { border-collapse: collapse; width: 100%; font-size: 14px; }
th, td { padding: 7px 10px; text-align: left; border-bottom: 1px solid var(--grid); white-space: nowrap; }
th { color: var(--ink2); font-weight: 500; }
.num { text-align: right; font-variant-numeric: tabular-nums; }
td.empty { color: var(--ink2); text-align: center; }
table.grid { border-collapse: separate; border-spacing: 2px; width: auto; }
table.grid th, table.grid td { border: none; text-align: center; }
table.grid td.cell { min-width: 58px; border-radius: 4px; font-weight: 600;
                     font-variant-numeric: tabular-nums; cursor: default; }
table.grid td.blank { background: var(--blank); border-radius: 4px; }
th.rowhead { text-align: left !important; color: var(--ink); font-weight: 500; }
.sub { display: block; font-size: 12px; font-weight: 400; }
.legend { display: flex; flex-wrap: wrap; gap: 6px 16px; margin: 4px 0 10px; font-size: 13px; }
.key { display: inline-flex; align-items: center; gap: 6px; }
.swatch { width: 12px; height: 12px; border-radius: 3px; display: inline-block; }
svg { width: 100%; height: auto; display: block; }
svg .gridline { stroke: var(--grid); stroke-width: 1; }
svg .axis { stroke: var(--axis); stroke-width: 1; }
svg .tick { fill: var(--ink2); font-size: 11px; font-variant-numeric: tabular-nums; }
svg .axis-label { fill: var(--ink2); font-size: 11px; }
svg .label { fill: var(--ink); font-size: 12px; }
svg .value, svg .direct { fill: var(--ink2); font-size: 12px; }
svg .area { opacity: 0.10; }
svg .band { opacity: 0.16; }
svg .line { fill: none; stroke-width: 2; stroke-linejoin: round; }
svg .label-dash { stroke-width: 2; }
svg .dashed { stroke-dasharray: 5 4; }
svg.bars { max-width: 680px; }
.key svg { width: 22px; height: 10px; display: inline-block; }
.single { max-width: 820px; }
svg .marker { stroke: var(--surface); stroke-width: 2; }
svg .dot { opacity: 0.75; stroke: var(--surface); stroke-width: 1; }
svg .median { stroke: var(--ink); stroke-width: 2; stroke-linecap: round; }
svg .reference { stroke: var(--ink2); stroke-width: 1; stroke-dasharray: 4 3; }
svg .stack { stroke: var(--surface); stroke-width: 1.5; }
svg .zone { fill: transparent; }
svg .zone:hover { fill: var(--ink); fill-opacity: 0.05; }
svg .bar { fill: var(--type-del); }
svg .marker:hover, svg .dot:hover, svg .bar:hover, td.cell:hover, [data-tip]:focus {
  outline: none; stroke: var(--ink); stroke-width: 2; }
td.cell:hover, td.cell:focus { outline: 2px solid var(--ink); outline-offset: 1px; }
dl { display: grid; grid-template-columns: max-content 1fr; gap: 4px 16px; margin: 0; font-size: 14px; }
dd { margin: 0; overflow-wrap: anywhere; }
ul { margin: 0; padding-left: 20px; }
li { margin: 4px 0; }
code { font-size: 13px; }
#tip { position: fixed; pointer-events: none; background: var(--surface); color: var(--ink);
       border: 1px solid var(--border); border-radius: 8px; padding: 8px 10px; font-size: 13px;
       max-width: 360px; box-shadow: 0 4px 16px rgba(0,0,0,0.15); display: none; z-index: 10; }
@media (max-width: 600px) { .panels { grid-template-columns: 1fr; } }
.tabs { display: flex; gap: 4px; border-bottom: 1px solid var(--border); margin: 8px 0 16px;
        position: sticky; top: 0; z-index: 5; background: var(--page); padding-top: 6px;
        overflow-x: auto; scrollbar-width: none; }
.tabs button { white-space: nowrap; flex: none; }
.tabs button { font: inherit; font-weight: 500; color: var(--ink2); background: none; border: none;
               border-bottom: 2px solid transparent; padding: 8px 14px; cursor: pointer; }
.tabs button[aria-selected="true"] { color: var(--ink); border-bottom-color: var(--ink); }
.tab[hidden] { display: none; }
h2.part { font-size: 22px; margin: 40px 0 8px; display: flex; align-items: center; gap: 12px;
          counter-increment: part; }
h2.part::before { content: counter(part); display: inline-grid; place-items: center; width: 30px;
                  height: 30px; border-radius: 50%; background: var(--found); color: #ffffff;
                  font-size: 15px; font-weight: 600; }
.tab { counter-reset: part; }
h2.part:first-child { margin-top: 12px; }
.controls { display: flex; flex-wrap: wrap; gap: 10px 20px; align-items: center; margin: 0 0 12px;
            font-size: 14px; }
.controls select, .controls input[type=search] { font: inherit; color: var(--ink);
            background: var(--page); border: 1px solid var(--border); border-radius: 6px; padding: 4px 8px; }
.calls { max-height: 70vh; }
.calls.short { max-height: 420px; }
.calls thead th { position: sticky; top: 0; background: var(--surface); }
.calls td { font-size: 13px; }
tr.pass td:first-child { box-shadow: inset 3px 0 0 var(--found); }
details summary { cursor: pointer; color: var(--ink2); margin: 8px 0; }
.badge { display: inline-block; padding: 1px 9px; border-radius: 10px; font-size: 12px;
         font-weight: 600; background: var(--blank); color: var(--ink2); }
.badge.tp { background: var(--found); color: #ffffff; }
.badge.fp { background: var(--called); color: #0b0b0b; }
""")

# A floating tooltip for every element with data-tip, by mouse or keyboard focus
SCRIPT = """
// Tabs
for (const button of document.querySelectorAll('.tabs button')) {
  button.addEventListener('click', () => {
    for (const other of document.querySelectorAll('.tabs button')) {
      other.setAttribute('aria-selected', other === button ? 'true' : 'false');
    }
    for (const tab of document.querySelectorAll('.tab')) {
      tab.hidden = tab.id !== button.dataset.tab;
    }
  });
}

// Calls table
const callsData = document.getElementById('calls-data');
if (callsData) {
  const data = JSON.parse(callsData.textContent);
  const table = document.getElementById('calls-table');
  const sample = document.getElementById('calls-sample');
  const passOnly = document.getElementById('calls-pass');
  const search = document.getElementById('calls-search');
  const count = document.getElementById('calls-count');
  const head = document.createElement('tr');
  for (const column of data.columns) {
    const th = document.createElement('th');
    th.textContent = column.label;
    if (column.numeric) th.className = 'num';
    head.appendChild(th);
  }
  table.tHead.appendChild(head);
  function draw() {
    const rows = data.rows[sample.value] || [];
    const words = search.value.toLowerCase().trim();
    const body = document.createElement('tbody');
    let shown = 0;
    for (const row of rows) {
      const filter = row.FILTER !== undefined ? row.FILTER : row.filter;
      if (passOnly.checked && filter !== 'PASS') continue;
      if (words && !Object.values(row).join(' ').toLowerCase().includes(words)) continue;
      const tr = document.createElement('tr');
      if (filter === 'PASS') tr.className = 'pass';
      for (const column of data.columns) {
        const td = document.createElement('td');
        const value = row[column.key];
        const text = value === null || value === undefined ? '' : String(value);
        if (column.key === 'outcome' && text) {
          const badge = document.createElement('span');
          badge.className = 'badge ' + text.split(' ')[0].toLowerCase();
          badge.textContent = text;
          td.appendChild(badge);
        } else {
          td.textContent = text;
        }
        if (column.numeric) td.className = 'num';
        tr.appendChild(td);
      }
      body.appendChild(tr);
      shown += 1;
    }
    table.replaceChild(body, table.tBodies[0]);
    count.textContent = shown + ' of ' + rows.length + ' calls shown';
  }
  sample.addEventListener('change', draw);
  passOnly.addEventListener('change', draw);
  search.addEventListener('input', draw);
  draw();
}

const tip = document.getElementById('tip');
function show(target, x, y) {
  tip.textContent = target.dataset.tip;
  tip.style.display = 'block';
  const box = tip.getBoundingClientRect();
  tip.style.left = Math.max(8, Math.min(x + 14, window.innerWidth - box.width - 8)) + 'px';
  tip.style.top = Math.max(y - box.height - 10, 8) + 'px';
}
for (const target of document.querySelectorAll('[data-tip]')) {
  target.addEventListener('mousemove', e => show(target, e.clientX, e.clientY));
  target.addEventListener('mouseleave', () => tip.style.display = 'none');
  target.addEventListener('focus', () => {
    const r = target.getBoundingClientRect();
    show(target, r.left, r.top);
  });
  target.addEventListener('blur', () => tip.style.display = 'none');
}
"""


def page(title, heading, subtitle, tabs):
    """
    The whole HTML page. tabs: (name, HTML) or (name, HTML, wide); the first one is
    shown first. A wide tab, such as a table of calls, uses the whole window.

    :param title: Text included in the returned label or report.
    :type title: str
    :param heading: Text included in the returned label or report.
    :type heading: str
    :param subtitle: Text included in the returned label or report.
    :type subtitle: str
    :param tabs: Tab labels, rendered HTML and optional wide-layout flags.
    :type tabs: sequence[tuple]

    :returns: The whole HTML page. tabs: (name, HTML) or (name, HTML, wide); the first one
        is shown first. A wide tab, such as a table of calls, uses the whole window.
    :rtype: str
    """
    tabs = [tab if len(tab) == 3 else (tab[0], tab[1], False) for tab in tabs]
    buttons_parts = []
    for i, (name, _, _) in enumerate(tabs):
        buttons_parts.append((f'<button type="button" data-tab="tab{i}" aria-selected="{"true" if i == 0 else "false"}">'
            f'{escape(name)}</button>'))
    buttons = "".join(buttons_parts)
    panes_parts = []
    for i, (_, content, wide) in enumerate(tabs):
        panes_parts.append((f'<div class="tab{" wide" if wide else ""}" id="tab{i}"{" hidden" if i else ""}>'
            f'{content}</div>'))
    panes = "".join(panes_parts)
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{escape(title)}</title>
<style>{STYLE}</style>
</head>
<body>
<main>
<header class="hero">
<h1>{escape(heading)}</h1>
<p class="subtitle">{escape(subtitle)}</p>
</header>
<nav class="tabs">{buttons}</nav>
{panes}
</main>
<div id="tip" role="tooltip"></div>
<script>{SCRIPT}</script>
</body>
</html>
"""
