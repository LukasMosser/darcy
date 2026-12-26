"""Render SPE10 model 1 production histories and signed differences as a static SVG."""

import csv
import json
import math
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2] / "results/model1"
CASE = "SPE10-MOD01-01"
DAYS = tuple(range(10, 8001, 10))
DARCY, FLOW, JUTUL = "darcy-gpu", "flow-cpu", "jutul-gpu"
SOLVERS = {
    DARCY: ("Darcy CUDA", "#006c66"),
    FLOW: ("OPM Flow CPU", "#ad4d00"),
    JUTUL: ("JutulDarcy GPU", "#5942a6"),
}
INK, MUTED, GRID = "#172f46", "#405971", "#d9e3ea"


def read_history(path):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if tuple(float(row["day"]) for row in rows) != DAYS:
        raise ValueError(f"{path}: expected all 800 reports from day 10 through 8,000")
    data = {key: [float(row[key]) for row in rows] for key in ("FGPR", "FOPT")}
    if any(not math.isfinite(v) or v < -1e-8 for series in data.values() for v in series):
        raise ValueError(f"{path}: invalid or negative production")
    if any(v > w for v, w in zip(data["FOPT"], data["FOPT"][1:])):
        raise ValueError(f"{path}: decreasing cumulative oil")
    # These low gas rates are easier to compare in scf/day than in Mscf/day.
    data["FGPR"] = [v * 1000 for v in data["FGPR"]]
    return data


def load(root):
    files = {s: root / s / (CASE + ".csv") for s in SOLVERS}
    metadata = {s: json.loads(p.with_suffix(".json").read_text()) for s, p in files.items()}
    if len({m["deck_sha256"] for m in metadata.values()}) != 1:
        raise ValueError("The simulations used different input decks")
    data = {s: read_history(p) for s, p in files.items()}
    if data[FLOW]["FOPT"][-1] == 0:
        raise ValueError("Flow produced no oil, so relative differences are undefined")
    return data


def ticks(series, step):
    low = min(0, min(min(values) for values in series.values()))
    high = max(0, max(max(values) for values in series.values()))
    return range(step * math.floor(low / step), step * max(1, math.ceil(high / step)) + 1, step)


def render(data):
    """All lines use the original report endpoints without smoothing or downsampling."""
    elements, descriptions = [], []
    width, height = 518, 226
    title = "Gas displacement in SPE10 Model 1"

    def label(x, y, value, size=16, color=MUTED, weight=400, anchor="start"):
        elements.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" text-anchor="{anchor}" '
            f'fill="{color}" font-weight="{weight}">{escape(str(value))}</text>'
        )

    def rule(x, y, dx, dy=0, color=GRID):
        elements.append(f'<path d="M{x:.2f} {y:.2f}l{dx:.2f} {dy:.2f}" stroke="{color}"/>')

    def curve(solver, points, desc, thin=False):
        _, color = SOLVERS[solver]
        dash = ' stroke-dasharray="8 6"' if solver == JUTUL else ""
        size = {DARCY: 3, FLOW: 1.8, JUTUL: 2.5}[solver] * (0.8 if thin else 1)
        coords = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
        elements.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="{size:.2f}"{dash} '
            f'points="{coords}"><title>{escape(desc)}</title></polyline>'
        )

    def marker(x, y, radius=3.4):
        elements.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{radius}" fill="white" '
            f'stroke="{SOLVERS[FLOW][1]}" stroke-width="2"/>'
        )

    def legend(x, y, s, length=36, size=16):
        curve(s, [(x, y), (x + length, y)], SOLVERS[s][0])
        if s == FLOW:
            marker(x + length / 2, y)
        label(x + length + 10, y + 5, SOLVERS[s][0], size, INK, 500)

    def gas_inset(left, top, series):
        # Magnify the first gas arrival with the same linear scales for all solvers.
        values = {s: v[51:64] for s, v in series.items()}  # Days 520–640 inclusive
        limit = max(180, math.ceil(max(map(max, values.values())) / 20) * 20)
        x0, y0 = left + 301, top + 110
        elements.append(
            f'<rect x="{x0 - 45}" y="{y0 - 38}" width="256" height="149" '
            'fill="white" stroke="#d9e3ea" rx="5"/>'
        )
        label(x0 - 30, y0 - 16, "Gas breakthrough", 15, INK, 600)
        label(x0 + 193, y0 - 16, "scf/day", 13, anchor="end")
        for val in (0, limit // 2, limit):
            y = y0 + 82 * (1 - val / limit)
            rule(x0, y, 192)
            label(x0 - 8, y + 4.5, val, 13, anchor="end")
        for i in (0, 4, 8, 12):
            label(x0 + 16 * i, y0 + 101, 520 + i * 10, 13, anchor="middle")
        for s in (FLOW, DARCY, JUTUL):
            points = [(x0 + 16 * i, y0 + 82 * (1 - v / limit)) for i, v in enumerate(values[s])]
            curve(s, points, f"{SOLVERS[s][0]} gas production, days 520–640", thin=True)
        for i, v in enumerate(values[FLOW]):
            marker(x0 + 16 * i, y0 + 82 * (1 - v / limit), 2.3)

    def oil_table(left, top, series):
        x0, y0 = left + 205, top + 120
        elements.append(
            f'<rect x="{x0 - 15}" y="{y0 - 25}" width="323" height="126" '
            'fill="white" stroke="#d9e3ea" rx="5"/>'
        )
        label(x0, y0, "Oil at day 8,000", 15, INK, 600)
        label(left + width - 14, y0, "STB", 14, anchor="end")
        rule(x0, y0 + 9, width - 219)
        for i, s in enumerate(SOLVERS):
            y = y0 + 29 + i * 27
            legend(x0, y, s, 26, 15)
            label(left + width - 14, y + 5, f"{series[s][-1]:,.1f}", 16, INK, 600, "end")

    def panel(left, top, key, heading, unit, step, difference=False):
        series = {s: data[s][key] for s in SOLVERS}
        if difference:
            ref = series[FLOW]
            series = {s: [a - b for a, b in zip(v, ref, strict=True)] for s, v in series.items() if s != FLOW}
        axis = ticks(series, step)

        def x(day):
            return left + width * day / DAYS[-1]

        def y(val):
            return top + height * (axis[-1] - val) / (axis[-1] - axis[0])

        label(left, top - 25, heading, 19, INK, 600)
        label(left + width, top - 25, unit, 16, anchor="end")
        for val in axis:
            rule(left, y(val), width, color=GRID if val else "#8198aa")
            label(left - 12, y(val) + 5, f"{val:,}".replace("-", "−"), 15, anchor="end")
        for day in range(0, 8001, 2000):
            rule(x(day), top + height, 0, 5, "#8198aa")
            label(x(day), top + height + 24, f"{day:,}", 15, anchor="middle")
        for s in (FLOW, DARCY, JUTUL):
            if s not in series:
                continue
            values = series[s]
            desc = f"{heading}, {SOLVERS[s][0]}. Range {min(values):.4g} to {max(values):.4g} {unit}."
            descriptions.append(desc)
            curve(s, [(x(d), y(v)) for d, v in zip(DAYS, values, strict=True)], desc)
        if difference:
            for i, s in enumerate((DARCY, JUTUL)):
                values = series[s]
                if key == "FGPR":
                    n = max(range(len(values)), key=lambda j: abs(values[j]))
                    stat = f"{values[n]:+.2f} on day {DAYS[n]:,}"
                else:
                    stat = f"{values[-1]:+,.2f} STB  ({100 * values[-1] / ref[-1]:+.3f}%)"
                descriptions.append(f"{SOLVERS[s][0]} {heading.lower()} summary, {stat}.")
                left_stat, y_stat = left + i * 266, top + height + 69
                curve(s, [(left_stat, y_stat - 5), (left_stat + 24, y_stat - 5)], SOLVERS[s][0])
                label(left_stat + 32, y_stat, stat.replace("-", "−"), 16, SOLVERS[s][1], 600)
        else:
            for i in (0, 53, 59, 74, 99, 149, 199, 299, 399, 499, 599, 699, 799):
                marker(x(DAYS[i]), y(series[FLOW][i]))
            if key == "FGPR":
                gas_inset(left, top, series)
            else:
                oil_table(left, top, series)

    label(36, 45, title, 28, INK, 700)
    label(36, 76, "2,000 cells   ·   800 reports at 10-day intervals   ·   Time in days", 16)
    for s, x0 in zip(SOLVERS, (666, 846, 1048), strict=True):
        legend(x0, 46, s)
    rule(36, 98, 1208)
    panel(82, 160, "FGPR", "Gas production rate", "scf/day", 50)
    panel(700, 160, "FOPT", "Cumulative oil production", "STB", 10_000)
    elements.append('<rect y="440" width="1280" height="474" fill="#f5f8fb"/>')
    label(36, 479, "Differences from OPM Flow CPU", 23, INK, 700)
    label(1244, 477, "Positive values indicate higher production than Flow.", 16, anchor="end")
    panel(82, 546, "FGPR", "Gas rate difference", "scf/day", 5, True)
    panel(700, 546, "FOPT", "Cumulative oil difference", "STB", 100, True)
    label(82, 820, "Peak deviation by solver (scf/day)", 14)
    label(700, 820, "Day 8,000 differences", 14)
    rule(36, 860, 1208)
    label(36, 890, "All curves connect reported values. Open circles mark selected Flow results where the curves overlap.", 15)
    desc = "All horizontal axes show simulation days. Gas is in standard cubic feet per day and oil in stock tank barrels. "
    return "\n".join([
        ('<svg xmlns="http://www.w3.org/2000/svg" width="1280" height="914" viewBox="0 0 1280 914" '
        'role="img" aria-labelledby="title desc">'),
        f'<title id="title">{title}</title>',
        f'<desc id="desc">{escape(desc + " ".join(descriptions))}</desc>',
        '<rect width="1280" height="914" fill="white"/>',
        '<g font-family="Arial, Helvetica, sans-serif" stroke-linejoin="round">',
        *elements, "</g>", "</svg>", "",
    ])


def plot(root=ROOT):
    (root / "history.svg").write_text(render(load(root)), encoding="utf-8")


if __name__ == "__main__":
    try:
        plot()
    except (OSError, ValueError, KeyError) as err:
        raise SystemExit(f"Cannot plot SPE10 model 1 histories. {err}") from err
