"""Draw Norne's winter tracer history from the archived Flow and H100 results."""

import itertools
import json
import math
from pathlib import Path
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parents[2] / "results/norne/winter"
DAYS = (341, 345, 360, 390, 414, 421, 424, 439, 441, 452, 475, 480, 484, 502)
INK, MUTED, GRID = "#102e43", "#465e70", "#d5e0e5"
TEAL, BLUE, AMBER = "#00766e", "#4864ac", "#aa4d08"
MODES = {
    "flow": ("OPM Flow", INK),
    "adaptive": ("Adaptive", TEAL),
    "previous": ("Previous", BLUE),
    "gpu": ("Coarse replay", AMBER),
}
TINTS = ("#e4f3f0", "#f2f4f5", "#ffedce", "#ffd1ac")


def series(meta, flow):
    """Match original report dates, discarding each solver's intermediate steps."""
    if (
        meta["manifest_sha256"] != flow["manifest_sha256"]
        or flow["units"]["FTPTSEA"] != "SM3"
        or flow["units"]["WWIR"] != "SM3/DAY"
        or flow["cap_days"] != 0.25
    ):
        raise ValueError("Inconsistent inputs, units or Flow cap")
    dates = [r["TIME"] for r in flow["reports"]]
    if len(dates) != 40 or tuple(dates[-len(DAYS) :]) != DAYS:
        raise ValueError("Missing winter reports")
    values, counts = {}, {}
    for mode in MODES:
        if mode == "flow":
            reports = flow["reports"]
            counts[mode] = flow["with_output"]["steps"]
        else:
            run = meta[mode]["validation"]
            reports = [r for r in run["reports"] if r["report"]]
            counts[mode] = run["accepted"]
        if [r["TIME"] for r in reports] != dates:
            raise ValueError(f"Different {mode} report dates")
        litres = [1000 * r["FTPTSEA"] for r in reports[-len(DAYS) :]]
        if litres != sorted(litres) or not all(
            math.isfinite(v) and v > 0 for v in litres
        ):
            raise ValueError(f"Invalid cumulative {mode} tracer volumes")
        values[mode] = litres
    return values, counts


def number(value):
    return (
        f"{value:,.3f}"
        if value < 1
        else f"{value:,.2f}"
        if value < 100
        else f"{value:,.0f}"
    )


def chart(meta, flow):
    values, counts = series(meta, flow)
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="828" viewBox="0 0 1120 828" role="img" aria-labelledby="title desc">',
        '<title id="title">Norne winter seawater tracer production</title>',
        (
            '<desc id="desc">Cumulative seawater tracer from day 341 to 502. '
            f"At day 502, OPM Flow produced {number(values['flow'][-1])} standard litres "
            f"and adaptive Darcy produced {number(values['adaptive'][-1])}. "
            "The table compares three Darcy H100 timestep policies at each of the fourteen reports.</desc>"
        ),
        '<rect width="100%" height="100%" fill="white"/>',
        '<g font-family="Helvetica Neue,Arial,sans-serif">',
    ]

    def text(x, y, s, size=16, color=INK, weight=400, anchor="start"):
        svg.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{color}" '
            f'font-weight="{weight}" text-anchor="{anchor}">{escape(str(s))}</text>'
        )

    def rect(x, y, w, h=1, fill=GRID):
        svg.append(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" fill="{fill}"/>'
        )

    def trace(mode, points):
        color = MODES[mode][1]
        dash = ' stroke-dasharray="6 5"' if mode == "previous" else ""
        path = "L".join(f"{x:.2f} {y:.2f}" for x, y in points)
        svg.append(
            f'<path d="M{path}" fill="none" stroke="{color}" stroke-width="2.6"{dash}/>'
        )
        for x0, y0 in points:
            if mode == "flow":
                svg.append(
                    f'<circle cx="{x0:.2f}" cy="{y0:.2f}" r="5.5" fill="white" stroke="{color}" stroke-width="2"/>'
                )
            elif mode == "gpu":
                rect(x0 - 3, y0 - 3, 6, 6, color)
            elif mode == "adaptive":
                svg.append(
                    f'<circle cx="{x0:.2f}" cy="{y0:.2f}" r="3.6" fill="{color}"/>'
                )

    text(36, 43, "Norne / Winter tracer production", 28, INK, 700)
    text(1084, 42, "DAY 502  /  23 MARCH 1999", 16, TEAL, 700, "end")
    rect(36, 63, 1048)
    text(36, 102, "Cumulative seawater tracer produced", 21, INK, 700)
    text(710, 101, "Standard litres · Log scale", 16, MUTED, 400, "end")

    def x(day):
        return 101 + (day - DAYS[0]) * 609 / (DAYS[-1] - DAYS[0])

    low = math.floor(math.log10(min(v[0] for v in values.values())))
    high = math.ceil(math.log10(max(v[-1] for v in values.values())))

    def y(value):
        return 378 - (math.log10(value) - low) * 238 / (high - low)

    rect(x(341), 136, x(345) - x(341), 242, "#ffeed2")
    for power in range(low, high + 1):
        tick = 10**power
        rect(101, y(tick), 609)
        text(86, y(tick) + 5, f"{tick:,}", 15, MUTED, 400, "end")
    for mode in ("gpu", "previous", "flow", "adaptive"):
        trace(mode, [(x(d), y(v)) for d, v in zip(DAYS, values[mode], strict=True)])
    text(38, 407, "Day", 15, MUTED)
    for day in (341, 360, 390, 414, 441, 475, 502):
        rect(x(day), 384, 1, 5, MUTED)
        text(x(day), 407, day, 15, MUTED, 400, "middle")

    # Every interval here ends at an original report. Read the active
    # injectors and the observed rates directly from the Flow archive.
    rect(741, 84, 1, 430)
    text(770, 102, "Day 502", 21, INK, 700)
    for px, name, align in (
        (770, "Method", "start"),
        (980, "Steps", "end"),
        (1084, "Litres", "end"),
    ):
        text(px, 139, name, 15, MUTED, 600, align)
    for i, (mode, (name, color)) in enumerate(MODES.items()):
        py = 170 + 34 * i
        trace(mode, [(775, py), (797, py)])
        text(809, py + 5, name, 16, color, 600)
        text(980, py + 5, f"{counts[mode]:,}", 16, MUTED, 400, "end")
        text(1084, py + 5, number(values[mode][-1]), 16, color, 600, "end")
    rect(770, 300, 314)
    text(770, 337, "Surface water injection", 21, INK, 700)
    text(770, 365, "Peak reported rate in Flow · Sm³/day", 16, MUTED)
    text(770, 405, "Well", 15, MUTED, 600)
    text(944, 405, "Days", 15, MUTED, 600, "end")
    text(1084, 405, "Peak", 15, MUTED, 600, "end")
    reports = flow["reports"][-len(DAYS) :]
    for i, well in enumerate(("C-1H", "C-2H", "C-4H")):
        py = 438 + 32 * i
        text(38, py + 5, well, 15, MUTED)
        rect(101, py - 4, 609, 8, "#e7eef2")
        active = [
            (a["TIME"], b["TIME"], b[f"WWIR_{well}"])
            for a, b in itertools.pairwise(reports)
            if b[f"WWIR_{well}"] > 0
        ]
        if not active or any(a[1] != b[0] for a, b in itertools.pairwise(active)):
            raise ValueError(f"Expected one winter water injection interval for {well}")
        start, end = active[0][0], active[-1][1]
        rect(x(start), py - 6, x(end) - x(start), 12, BLUE)
        text(770, py + 5, well, 16, INK, 600)
        text(944, py + 5, f"{start:g}–{end:g}", 16, INK, 400, "end")
        text(1084, py + 5, f"{max(a[2] for a in active):,.0f}", 16, BLUE, 600, "end")

    rect(36, 535, 1048)
    text(36, 574, "Darcy H100 errors relative to OPM Flow", 21, INK, 700)
    text(561, 573, "Absolute error", 15, MUTED, 600)
    for i, limit in enumerate(("<1%", "1–5%", "5–20%", "≥20%")):
        left = 694 + i * 101
        rect(left, 560, 18, 15, TINTS[i])
        text(left + 25, 573, limit, 15, MUTED)
    text(36, 611, "Day", 15, MUTED, 600)
    text(36, 642, "OPM Flow (L)", 16, INK, 600)
    for i, day in enumerate(DAYS):
        px = 163 + 66 * i
        text(px + 32, 611, day, 15, MUTED, 600, "middle")
        text(px + 32, 642, number(values["flow"][i]), 15, INK, 400, "middle")
    for j, mode in enumerate(("adaptive", "previous", "gpu")):
        name, color = MODES[mode]
        py = 674 + j * 36
        text(36, py + 5, name, 16, color, 600)
        for i, (actual, ref) in enumerate(
            zip(values[mode], values["flow"], strict=True)
        ):
            error = 100 * (actual / ref - 1)
            magnitude = abs(error)
            digits = 2 if magnitude < 1 else 1 if magnitude < 100 else 0
            rounded = round(error, digits)
            tint = TINTS[sum(abs(rounded) >= lim for lim in (1, 5, 20))]
            px = 163 + 66 * i
            rect(px, py - 16, 63, 32, tint)
            label = f"{rounded:+,.{digits}f}%".replace("-", "−") if rounded else "0.00%"
            text(
                px + 32, py + 5, label, 13 if len(label) > 7 else 14, INK, 600, "middle"
            )
    text(
        36,
        792,
        "The Flow reference caps steps at six hours after day 252. Coarse replay follows Flow’s 58 endpoints with two extra steps.",
        16,
        MUTED,
    )
    text(
        36,
        815,
        "The shaded interval marks the field shutdown on days 341–345. Positive errors indicate more tracer than Flow.",
        16,
        MUTED,
    )
    svg.append("</g></svg>")
    return "\n".join(svg) + "\n"


if __name__ == "__main__":
    h100, refined = (
        json.loads((ROOT / f"{name}.json").read_text())
        for name in ("h100", "refined_flow-4")
    )
    (ROOT / "winter.svg").write_text(chart(h100, refined))
