"""Plot day-341 water tracer fields and production from the offline Norne runs."""

import csv
import hashlib
import itertools
import json
import math
import sys
from bisect import bisect_right
from pathlib import Path
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from bench.flow.run import arrays
from bench.norne.history_compare import _reference

OUT = ROOT / "results/norne/sea"
RAW = ROOT / ".data/norne-341"
FLOW = RAW.with_name("norne-341-flow") / "NORNE_ATW2013.UNRST"
I, J, K = range(16, 33), range(34, 54), 18
INK, MUTED, GRID = "#102e43", "#465e70", "#d5e0e5"
TEAL, BLUE = "#007e78", "#326ba1"
# The first and last bins are open ended. In particular Flow can exceed 100%.
LEVELS = (0.01, 0.1, 1, 5, 10, 25, 50, 90)
PLUME = [
    "#edf3f5",
    "#c3e9e5",
    "#8fd9cd",
    "#51c5b3",
    "#17a499",
    "#09818a",
    "#116074",
    "#164569",
    "#10274f",
]
DELTAS = (-0.2, -0.1, -0.05, -0.01, 0.01, 0.05, 0.1, 0.2)
DIFF = [
    "#193b71",
    "#2b69a1",
    "#68a4ca",
    "#b0d5e6",
    "#edf3f5",
    "#f8d5ad",
    "#f6a05e",
    "#dc632a",
    "#a13017",
]


def fields(path):
    """Join by zero-based global cell ID, then address the maps by one-based IJK."""
    dims = next(
        v[1:4] for k, v in arrays(FLOW.with_suffix(".EGRID")) if k == "GRIDHEAD"
    )
    if dims != (46, 112, 22):
        raise ValueError("Unexpected Norne grid")
    ids, data = _reference(FLOW, 27, 341, {"sea": "SEAF"})
    ref = dict(zip(ids, data["SEAF"], strict=True))
    cells = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream, strict=True):
            g, value = int(row["global"]), float(row["sea"])
            if g in cells or g not in ref or not math.isfinite(value):
                raise ValueError(f"Invalid Darcy cell {g}")
            cells[g] = (ref[g], value, value - ref[g])
    if len(cells) != len(ids) or len(ids) != 44431:
        raise ValueError("Incomplete active grid")
    nx, ny, _ = dims
    return {
        (g % nx + 1, g // nx % ny + 1, g // (nx * ny) + 1): v for g, v in cells.items()
    }


def production(flow, meta):
    steps = [r["TIME"] for r in flow["substeps"]]
    if (
        flow["units"]["FTPTSEA"] != "SM3"
        or flow["manifest_sha256"] != meta["manifest_sha256"]
        or meta["endpoints"] != steps
        or [r["TIME"] for r in meta["gpu"]["validation"]["reports"]] != steps
    ):
        raise ValueError("Inconsistent deck, units or matched timesteps")
    for run in (flow["substeps"], meta["gpu"]["validation"]["reports"]):
        if any((r["FTIRSEA"] > 0) != (252 < r["TIME"] <= 326) for r in run):
            raise ValueError("Unexpected tracer injection interval")

    def sample(name, count, row):
        litres = row["FTPTSEA"] * 1000
        if row["TIME"] != 341 or not math.isfinite(litres) or litres <= 0:
            raise ValueError(f"Invalid final FTPTSEA for {name}")
        return name, count, litres

    rows = [sample("OPM Flow", len(steps), flow["reports"][-1])]
    for mode in ("gpu", "adaptive"):
        run = meta[mode]["validation"]
        name = "Darcy matched" if mode == "gpu" else "Darcy adaptive"
        rows.append(sample(name, run["accepted"], run["reports"][-1]))
    for cap in (10, 5, 2, 1):
        run = meta["refinement"][str(cap)]
        ends = run["endpoints"]
        if (
            [t for t in ends if t <= 252] != [t for t in steps if t <= 252]
            or not set(steps).issubset(ends)
            or run["accepted"] != len(ends)
            or any(
                b <= a or (a >= 252 and b - a > cap + 1e-9)
                for a, b in itertools.pairwise(ends)
            )
        ):
            raise ValueError(f"Unexpected refinement for the {cap}-day cap")
        rows.append(sample(f"Darcy {cap}-day cap", run["accepted"], run["final"]))
    return rows


def chart(cells, rows, injector, stats):
    width, height = 1080, 940
    worst = max(cells, key=lambda pos: abs(cells[pos][2]))
    rmse = math.sqrt(math.fsum(v[2] ** 2 for v in cells.values()) / len(cells))
    if not math.isclose(rmse, stats["rmse"]) or not math.isclose(
        abs(cells[worst][2]), stats["max_abs"]
    ):
        raise ValueError("Cell data disagree with archived H100 error statistics")
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">',
        '<title id="title">Seawater tracer at Norne on day 341</title>',
        f'<desc id="desc">Layer {K} near C-1H, with matched concentrations and Darcy minus Flow. '
        f"The largest absolute difference is {100 * abs(cells[worst][2]):.3f} percentage points at {worst}. "
        "Cumulative tracer production in standard litres. "
        + ", ".join(f"{name} {v:.5g}" for name, _, v in rows)
        + ".</desc>",
        (
            '<defs><pattern id="mask" width="7" height="7" patternUnits="userSpaceOnUse">'
            '<rect width="7" height="7" fill="#fbfcfd"/>'
            '<path d="M0 7L7 0" stroke="#c3d0d7" stroke-width="1.4"/></pattern></defs>'
        ),
        '<rect width="100%" height="100%" fill="white"/>',
        '<g font-family="Helvetica Neue,Arial,sans-serif">',
    ]

    def label(x, y, text, size=16, color=INK, weight=400, anchor="start"):
        svg.append(
            f'<text x="{x:g}" y="{y:g}" font-size="{size}" font-weight="{weight}" '
            f'text-anchor="{anchor}" fill="{color}">{escape(str(text))}</text>'
        )

    def box(x, y, w, h, color=GRID):
        svg.append(
            f'<rect x="{x:g}" y="{y:g}" width="{w:g}" height="{h:g}" fill="{color}"/>'
        )

    def marker(x, y):
        for color, stroke in ((INK, 5), ("white", 2.5)):
            svg.append(
                f'<circle cx="{x}" cy="{y}" r="5.5" fill="none" stroke="{color}" stroke-width="{stroke}"/>'
            )

    label(36, 41, "Seawater tracer at Norne", 27, INK, 700)
    label(1044, 40, "DAY 341   /   13 OCTOBER 1998", 16, TEAL, 700, "end")
    box(36, 59, 1008, 1)
    label(
        36,
        90,
        f"Layer K = {K}   ·   {rows[0][1]} matched timesteps   ·   SEA injection from day 252 to 326",
        17,
        MUTED,
    )
    marker(730, 84)
    label(749, 90, "C-1H injector")
    box(886, 75, 20, 20, "url(#mask)")
    label(916, 90, "Inactive cells")
    y0, step = 144, 15
    for p, title in enumerate(("OPM Flow", "Darcy H100", "Darcy − Flow")):
        x0 = 69 + 347 * p
        w, h = len(I) * step, len(J) * step
        label(x0 + w / 2, 128, title, 20, INK, 700, "middle")
        levels, palette = (DELTAS, DIFF) if p == 2 else (LEVELS, PLUME)
        bins = [[] for _ in palette]
        box(x0, y0, w, h, "url(#mask)")
        for j in J:
            y = y0 + (j - J.start) * step
            if j % 4 == 0:
                label(x0 - 9, y + 13, j, 15, MUTED, 400, "end")
            for i in I:
                x = x0 + (i - I.start) * step
                if j == J.start and i % 4 == 0:
                    label(x + step / 2, y0 + h + 21, i, 15, MUTED, 400, "middle")
                if (values := cells.get((i, j, K))) is not None:
                    bins[bisect_right(levels, values[p] * 100)].append(
                        f"M{x} {y}h{step}v{step}h-{step}z"
                    )
        for color, paths in zip(palette, bins, strict=True):
            if paths:
                svg.append(
                    f'<path d="{"".join(paths)}" fill="{color}" stroke="white" stroke-opacity=".45" stroke-width=".5"/>'
                )
        marker(
            x0 + (injector[0] - I.start + 0.5) * step,
            y0 + (injector[1] - J.start + 0.5) * step,
        )
        label(x0 - 19, y0 + 15, "J", 15, INK, 700, "middle")
        label(x0 + w + 17, y0 + h + 21, "I", 15, INK, 700)

    def legend(x, heading, levels, colors):
        label(x, 500, heading, 17, INK, 600)
        for i, color in enumerate(colors):
            box(x + 52 * i, 513, 51, 16, color)
        for i, edge in enumerate(levels, 1):
            label(
                x + 52 * i, 549, f"{edge:g}".replace("-", "−"), 15, MUTED, 400, "middle"
            )

    legend(36, "SEA concentration in water (%)", LEVELS, PLUME)
    legend(576, "Signed difference (percentage points)", DELTAS, DIFF)
    label(
        36,
        583,
        f"All {len(cells):,} cells   ·   RMSE {100 * rmse:.4f} percentage points",
        16,
        MUTED,
    )
    label(
        1044,
        583,
        f"Peak difference   ·   {cells[worst][2] * 100:+.3f} percentage points at {worst}",
        16,
        MUTED,
        400,
        "end",
    )
    box(36, 601, 1008, 1)
    label(36, 636, "Cumulative SEA production", 21, INK, 700)
    label(
        1044,
        635,
        "FTPTSEA   ·   Litres at standard conditions   ·   Log scale",
        16,
        MUTED,
        400,
        "end",
    )
    label(255, 672, "Steps", 15, MUTED, 600, "end")
    label(1044, 672, "Litres", 15, MUTED, 600, "end")
    lo = math.floor(math.log10(min(row[2] for row in rows)))
    hi = math.ceil(math.log10(max(row[2] for row in rows)))

    def scale(v):
        return 308 + (math.log10(v) - lo) * 608 / (hi - lo)

    for n in range(lo, hi + 1):
        x = scale(10**n)
        label(x, 672, f"{10**n:g}", 15, MUTED, 400, "middle")
        box(x, 681, 1, 210, GRID)
    for i, (name, count, litres) in enumerate(rows):
        y = 698 + i * 29 + (8 if i > 2 else 0)
        color = INK if i == 0 else TEAL if i < 3 else BLUE
        label(36, y + 5, name, 16, color, 600)
        label(255, y + 5, count, 16, INK, 400, "end")
        box(308, y, 608, 1, "#e5edef")
        svg.append(
            f'<circle cx="{scale(litres):.2f}" cy="{y}" r="6.5" fill="{color}" stroke="white" stroke-width="1.5"/>'
        )
        label(1044, y + 5, f"{litres:.5g}", 16, color, 600, "end")
    label(
        36,
        922,
        "Capped runs use Flow’s timesteps through day 252, then split only the steps longer than the cap.",
        16,
        MUTED,
    )
    svg.append("</g></svg>")
    return "\n".join(svg) + "\n"


def main():
    flow = json.loads((OUT / "flow.json").read_text())
    meta = json.loads((OUT / "h100.json").read_text())
    for path, expected in (
        (FLOW.with_suffix(".EGRID"), flow["grid_sha256"]),
        (FLOW, flow["restart_sha256_by_day"]["341"]),
    ):
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"{path.name} differs from the archived Flow inputs")
    cells = fields(RAW / "gpu/day-341.csv")
    (injector,) = [
        pos for pos in flow["open_connections"]["341"]["C-1H"] if pos[2] == K
    ]
    if tuple(injector) not in cells:
        raise ValueError("Inactive C-1H completion")
    stats = meta["gpu"]["cell_errors"]["341"]["sea"]
    (OUT / "sea.svg").write_text(chart(cells, production(flow, meta), injector, stats))


if __name__ == "__main__":
    main()
