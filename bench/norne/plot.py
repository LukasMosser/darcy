"""Regenerate the day-zero figure from the repository root.

cargo run --release --bin darcy-init -- .data/norne/NORNE_ATW2013.DATA --cells /tmp/darcy-norne-cells.csv
python3 bench/norne/plot.py /tmp/darcy-norne-cells.csv
"""

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

INK, MUTED, LINE = "#142f43", "#476478", "#dce6eb"
GAS, OIL, WATER = "#b34260", "#efa83f", "#2086ac"
PALETTE = ["#212d59", "#29567b", "#137f8a", "#2fa48c", "#97cb72", "#f8db62"]
OUT = Path(__file__).resolve().parents[2] / "results/norne/initial.svg"


def aggregate(path):
    # Weight saturations and pressure by the pressure-adjusted pore volume.
    plan = defaultdict(lambda: [0.0, 0.0])
    phases = defaultdict(lambda: [0.0, 0.0, 0.0])
    pressures = defaultdict(lambda: [0.0, 0.0, math.inf, -math.inf])
    counts = defaultdict(int)
    seen = set()
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            i, r = int(row["global"]), int(row["eqlnum"])
            x, y, z, p, pv, sw, sg = (
                float(row[k]) for k in ("x", "y", "depth", "pressure", "pore_volume", "sw", "sg")
            )
            if (
                i in seen
                or pv <= 0
                or not math.isfinite(x + y + z + p + pv + sw + sg)
                or min(sw, sg, 1 - sw - sg) < -1e-8
            ):
                raise ValueError(f"Invalid cell {i}")
            seen.add(i)
            counts[r] += 1
            b = plan[math.floor(x / 100), math.floor(y / 100)]
            b[0] += pv
            b[1] += pv * (1 - sw)
            layer = math.floor(z / 10)
            s = phases[r, layer]
            for j, sat in enumerate((sg, 1 - sw - sg, sw)):
                s[j] += pv * sat
            q = pressures[layer]
            q[0] += pv
            q[1] += pv * p
            q[2], q[3] = min(q[2], p), max(q[3], p)
    if len(seen) != 44431 or set(counts) != set(range(1, 6)):
        raise ValueError("Expected a complete Norne day-zero state")
    return plan, phases, pressures, counts


def render(path):
    plan, phases, pressures, counts = aggregate(path)
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1440 820" width="1440" height="820" role="img" aria-labelledby="name desc">',
        '<title id="name">Norne reservoir at day zero</title>',
        '<desc id="desc">Hydrocarbon saturation in map view, fluid fractions by depth for five equilibrium regions and pressure by depth. Region 4 contains water only.</desc>',
        '<rect width="1440" height="820" fill="white"/>',
        '<g font-family="Arial, Helvetica, sans-serif" shape-rendering="crispEdges">',
    ]

    def label(x, y, text, size=16, color=MUTED, align="start", weight=400):
        svg.append(
            f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" font-weight="{weight}" text-anchor="{align}">{text}</text>'
        )

    def box(x, y, w, h, color):
        svg.append(f'<rect x="{x:g}" y="{y:g}" width="{w:g}" height="{h:g}" fill="{color}"/>')

    label(38, 53, "Norne at day zero", 37, INK, weight=700)
    label(
        1402,
        51,
        f"Darcy   /   Norne ATW 2013   /   {sum(counts.values()):,} active cells",
        19,
        align="end",
    )
    box(38, 79, 1364, 1, LINE)
    label(38, 121, "Hydrocarbon saturation", 23, INK, weight=700)
    label(38, 151, "Oil and free gas across all layers in 100 m map bins")
    label(650, 121, "Pore space by equilibrium region", 23, INK, weight=700)
    for x, name, color in [(650, "Free gas", GAS), (768, "Oil", OIL), (842, "Water", WATER)]:
        box(x, 138, 14, 14, color)
        label(x + 22, 151, name)
    label(1180, 121, "Pressure", 23, INK, weight=700)
    box(1180, 143, 22, 3, INK)
    label(1209, 151, "Mean")
    box(1280, 138, 22, 14, "#abc9d6")
    label(1309, 151, "Range")
    # Equal scales, north up. Group bins by color for a compact SVG.
    box(94, 214, 480, 480, "#f1f5f7")
    for k in range(2, 9, 2):
        x, y = 94 + 60 * (k - 1), 694 - 60 * (k - 1)
        box(x, 214, 1, 480, LINE)
        box(94, y, 480, 1, LINE)
        label(x, 718, str(454 + k), align="middle")
        label(83, y + 5, f"{7318 + k:,}", align="end")
    label(94, 195, "Northing (km)")
    label(334, 744, "Easting (km)", align="middle")
    bins = defaultdict(list)
    for (i, j), (pv, hc) in sorted(plan.items()):
        k = min(89, max(0, int(100 * hc / pv)))
        x, y = 94 + 6 * (i - 4550), 694 - 6 * (j - 73190 + 1)
        bins[k].append(f"M{x} {y}h6v6h-6z")
    rgb = [bytes.fromhex(c[1:]) for c in PALETTE]
    for k in range(90):
        i, t = divmod(k * 5, 90)
        color = "#" + bytes(round(a + (b - a) * t / 90) for a, b in zip(rgb[i], rgb[i + 1])).hex()
        box(280 + 3 * k, 183, 3, 14, color)
        svg.append(f'<path fill="{color}" d="{"".join(bins[k])}"/>')
    label(270, 196, "0%", align="end")
    label(560, 196, "90%")

    # Ten-metre intervals. Pale bands have no cell centers.
    label(650, 194, "Depth (m)", align="middle")
    for r, n in sorted(counts.items()):
        x = 701 + 93 * (r - 1)
        label(x + 39, 188, f"R{r}", 17, INK, "middle", 700)
        label(x + 39, 207, f"{n:,}", 14, align="middle")
        box(x, 214, 78, 488, "#f1f5f7")
        for k in range(246, 307):
            if (r, k) not in phases:
                continue
            v = phases[r, k]
            left = x
            for value, color in zip(v, (GAS, OIL, WATER)):
                width = 78 * value / sum(v)
                if width > 0:
                    box(left, 214 + 8 * (k - 246), width, 8, color)
                left += width
    label(925, 729, "Each row spans 0–100% of the bin’s pore space", align="middle")
    for k in range(250, 301, 10):
        y = 214 + 8 * (k - 246)
        label(684, y + 5, f"{10 * k:,}", align="end")
        svg.append(
            f'<path d="M692 {y}H1400" stroke="#7692a5" opacity=".38" stroke-dasharray="3 3"/>'
        )
    for p in (260, 280, 300, 315):
        x = 1180 + 4 * (p - 260)
        box(x, 214, 1, 488, LINE)
        label(x, 730, p, align="middle")
    label(1290, 194, "Field pressure (bar absolute)", 15, align="middle")
    curve = []
    for k, (pv, weighted, low, high) in sorted(pressures.items()):
        y = 214 + 8 * (k - 246)
        box(1180 + 4 * (low - 260), y, 4 * (high - low), 8, "#abc9d6")
        curve.append(f"{1180 + 4 * (weighted / pv - 260):.2f},{y + 4}")
    svg.append(
        f'<polyline shape-rendering="geometricPrecision" points="{" ".join(curve)}" fill="none" stroke="{INK}" stroke-width="3"/>'
    )
    box(38, 765, 1364, 1, LINE)
    label(
        38,
        795,
        "Means use pore-volume weights. Depth bins span 10 m. Pale bins contain no cell centers. Counts above the bars are active cells.",
    )
    return "\n".join([*svg, "</g>", "</svg>", ""])


if __name__ == "__main__":
    OUT.write_text(render(Path(sys.argv[1])), encoding="utf-8")
