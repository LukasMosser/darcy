"""Render the two timing comparisons and seven Norne pressure errors offline."""

import json
import math
from pathlib import Path
from xml.sax.saxutils import escape

OUT = Path(__file__).resolve().parents[2] / "results/norne/extended"
INK = "#112c40"
MUTED = "#425d70"
LIGHT = "#d9e3e6"
TEAL = "#007d77"
BLUE = "#356fa5"


def chart():
    paired, cuda = [
        json.loads((OUT / name).read_text()) for name in ("paired.json", "h100.json")
    ]
    times = {k: cuda[k]["medians"]["process_s"] for k in ("cpu", "linear", "gpu")}
    times.update({k: v["process_s"] for k, v in paired["medians"].items()})
    errors = sorted(
        (int(day), 1000 * row["pressure"]["rmse"])
        for day, row in cuda["gpu"]["cell_errors"].items()
    )
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="614" viewBox="0 0 1100 614" role="img" aria-labelledby="title desc">',
        '<title id="title">Norne ATW 2013 through day 143</title>',
        (
            f'<desc id="desc">Moving Darcy assembly to the H100 cuts process time from {times["linear"]:.2f} to {times["gpu"]:.2f} seconds. '
            f"On a separate CPU host Darcy takes {times['darcy']:.2f} seconds and Flow takes {times['flow']:.2f} seconds. "
            f"GPU pressure RMSE against Flow peaks at {max(v for _, v in errors):.3f} millibars.</desc>"
        ),
        '<rect width="1100" height="614" fill="white"/>',
        '<g font-family="Helvetica Neue, Arial, sans-serif">',
    ]

    def label(x, y, text, size=16, color=INK, weight=400, anchor="start"):
        svg.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" fill="{color}">{escape(text)}</text>'
        )

    def box(x, y, w, h, color=LIGHT):
        svg.append(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h}" fill="{color}"/>'
        )

    label(36, 42, "Norne   /   6 November 1997 – 29 March 1998", 25, INK, 700)
    label(1064, 40, "44,431 ACTIVE CELLS", 15, TEAL, 700, "end")
    box(36, 62, 1028, 1)
    label(36, 96, "End-to-end time", 20, INK, 700)
    label(1064, 96, "Median of three fresh processes per mode", 16, MUTED, 400, "end")

    def bar(x, y, start, name, key, color):
        width = times[key] * 20
        label(x, y + 5, name)
        box(start, y - 9, width, 18, color)
        label(start + width + 10, y + 5, f"{times[key]:.3f} s", 16, INK, 600)

    label(36, 135, "Darcy on the H100 host   ·   One CPU thread", 17, INK, 600)
    bar(36, 166, 245, "CPU only", "cpu", BLUE)
    bar(36, 201, 245, "GPU linear solve", "linear", "#6399ba")
    bar(36, 236, 245, "GPU assembly and solve", "gpu", TEAL)
    speedup = times["linear"] / times["gpu"]
    label(
        36,
        280,
        f"{speedup:.2f}× faster after moving assembly to the GPU",
        16,
        TEAL,
        600,
    )
    box(550, 117, 1, 169)
    label(582, 135, "Separate CPU host   ·   One core", 17, INK, 600)
    bar(582, 166, 691, "OPM Flow", "flow", MUTED)
    bar(582, 201, 691, "Darcy", "darcy", BLUE)
    speedup = times["flow"] / times["darcy"]
    label(582, 280, f"Darcy ran {speedup:.2f}× faster than CPU Flow", 16, BLUE, 600)
    box(36, 308, 1028, 1)

    label(36, 345, "Cell pressure RMSE against Flow", 20, INK, 700)
    label(1064, 345, "Darcy GPU   ·   Millibars", 16, MUTED, 400, "end")
    scale = 0.3 * max(1, math.ceil(max(v for _, v in errors) / 0.3))
    for i in range(4):
        y = 535 - i * 50
        box(83, y, 967, 1, LIGHT if i else MUTED)
        label(70, y + 5, f"{i * scale / 3:.1f}", 15, MUTED, 400, "end")
    points = [
        (83 + 967 * day / 150, 535 - 150 * value / scale) for day, value in errors
    ]
    coords = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
    svg.append(
        f'<polyline points="{coords}" fill="none" stroke="{TEAL}" stroke-width="3" stroke-linejoin="round"/>'
    )
    for (day, value), (x, y) in zip(errors, points, strict=True):
        svg.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="5" stroke="{TEAL}" stroke-width="3" fill="white"/>'
        )
        box(x - 26, y - 30, 52, 18, "white")
        label(x, y - 15, f"{value:.3f}", 16, INK, 600, "middle")
        box(x, 535, 1, 6, MUTED)
        label(x, 562, str(day), 15, MUTED, 400, "middle")
    label(566, 592, "Elapsed days", 16, MUTED, 400, "middle")
    svg.append("</g></svg>")
    (OUT / "extended.svg").write_text("\n".join(svg) + "\n")


if __name__ == "__main__":
    chart()
