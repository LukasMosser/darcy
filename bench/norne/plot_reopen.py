"""Draw Norne shutdown, completion crossflow and tracer sensitivity from archived JSON."""

import json
import math
from pathlib import Path
from xml.sax.saxutils import escape

OUT = Path(__file__).resolve().parents[2] / "results/norne/reopen"
INK, MUTED, GRID = "#102e43", "#465e70", "#d5e0e5"
TEAL, BLUE, AMBER = "#007d77", "#356fa5", "#9b4d0a"


def production(flow, meta, fine, quarter=None):
    """Cumulative tracer volume in standard mL. Keep the two Flow grids distinct."""
    steps = [r["TIME"] for r in flow["substeps"]]
    controls = {0.5: fine}
    if quarter is not None:
        controls[0.25] = quarter
    references = (flow, *controls.values())
    if (
        any(d["manifest_sha256"] != meta["manifest_sha256"] for d in references)
        or any(d["units"]["FTPTSEA"] != "SM3" for d in references)
        or meta["endpoints"] != steps
        or [r["TIME"] for r in meta["gpu"]["validation"]["reports"]] != steps
        or any(d["cap_days"] != cap for cap, d in controls.items())
    ):
        raise ValueError(
            "Inconsistent Norne inputs, timestep endpoints or tracer units"
        )

    def ml(run):
        last = run["reports"][-1]
        value = last["FTPTSEA"] * 1e6
        if last["TIME"] != 360 or not math.isfinite(value) or value <= 0:
            raise ValueError("Missing day 360 tracer volume")
        return value

    rows = []
    for key, name in (
        ("gpu", "Flow steps"),
        ("newton", "Newton only"),
        ("adaptive", "Tracer-aware"),
    ):
        run = meta[key]["validation"]
        rows.append(
            (name, run["accepted"], ml(run), ml(flow) if key == "gpu" else None)
        )
    for cap in (1, 0.5, 0.25):
        run = meta["refinement"][str(cap)]
        rows.append(
            (
                f"{24 * cap:g}-hour cap",
                run["accepted"],
                ml(run),
                ml(controls[cap]) if cap in controls else None,
            )
        )
    return rows


def chart(flow, meta, fine, quarter=None):
    rows = production(flow, meta, fine, quarter)
    well = flow["shutdown_c1h"]
    returned = well["returning_water_sm3_d"]
    if abs(well["net_water_sm3_d"]) > 1e-5 or not 0 < returned < 40:
        raise ValueError("Expected balanced water crossflow in C-1H")
    gpu = meta["gpu"]["validation"]["reports"]
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="758" viewBox="0 0 1100 758" role="img" aria-labelledby="title desc">',
        '<title id="title">Norne field shutdown and tracer production</title>',
        (
            '<desc id="desc">Oil production and gas injection stopped from day 341 to 345. '
            f"Flow recorded {returned:.2f} standard cubic metres per day circulating through C-1H. "
            f"At day 360, Flow reported {rows[0][3]:,.1f} mL of seawater tracer with its original steps "
            f"and {rows[4][3]:,.1f} mL with half-day reports and tighter tolerances.</desc>"
        ),
        '<rect width="100%" height="100%" fill="white"/>',
        '<g font-family="Helvetica Neue,Arial,sans-serif">',
    ]

    def label(x, y, text, size=16, color=INK, weight=400, anchor="start"):
        svg.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" font-weight="{weight}" '
            f'text-anchor="{anchor}" fill="{color}">{escape(str(text))}</text>'
        )

    def box(x, y, w, h, color=GRID):
        svg.append(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" fill="{color}"/>'
        )

    def point(x, y, radius=4.2, ref=True):
        style = (
            f'fill="white" stroke="{INK}" stroke-width="2.2"'
            if ref
            else f'fill="{TEAL}"'
        )
        svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{radius}" {style}/>')

    label(36, 43, "Norne   /   Four-day field shutdown", 27, INK, 700)
    label(1064, 42, "DAY 360   /   1 NOVEMBER 1998", 16, TEAL, 700, "end")
    box(36, 62, 1028, 1)
    label(36, 98, "Surface rates", 21, INK, 700)
    box(333, 90, 30, 3, TEAL)
    label(372, 97, "Darcy H100", 16)
    point(517, 91)
    label(530, 97, "OPM Flow")

    def x(t):
        return 96 + (t - 316) * 520 / 44

    for base, key, title, maximum, scale in (
        (220, "FOPR", "Oil production   ·   Sm³/day", 30000, 1),
        (350, "FGIR", "Gas injection   ·   million Sm³/day", 5, 1e6),
    ):

        def y(q, origin=base, full=maximum * scale):
            return origin - 74 * q / full

        label(36, base - 92, title, 16, MUTED)
        box(x(341), base - 74, x(345) - x(341), 74, "#ffeed2")
        for n in (0, maximum / 2, maximum):
            py = y(n * scale)
            box(96, py, 520, 1)
            label(85, py + 5, f"{n:,g}", 15, MUTED, 400, "end")
        # The reported end rate applies to the entire preceding step.
        path, points = [], []
        for a, b in zip(gpu, flow["substeps"], strict=True):
            day = b["TIME"]
            if day <= 316:
                continue
            for v in (a[key], b[key]):
                if not 0 <= v <= maximum * scale or (v == 0) != (341 < day <= 345):
                    raise ValueError(f"Unexpected {key} at day {day}")
            if not path:
                path.append(f"M96 {y(a[key]):.2f}")
            path.append(f"V{y(a[key]):.2f}H{x(day):.2f}")
            points.append((x(day), y(b[key])))
        svg.append(
            f'<path d="{"".join(path)}" fill="none" stroke="{TEAL}" stroke-width="3.5" stroke-linejoin="round"/>'
        )
        for px, py in points:
            point(px, py)
    label(x(343), 128, "Shutdown", 15, AMBER, 600, "middle")
    label(36, 379, "Day", 15, MUTED)
    for day in (316, 326, 329, 341, 345, 352.5, 360):
        box(x(day), 357, 1, 5, MUTED)
        label(x(day), 379, day, 15, MUTED, 400, "middle")

    box(650, 83, 1, 300)
    label(680, 98, "Water crossflow in C-1H", 21, INK, 700)
    label(680, 128, "OPM Flow   ·   Day 345   ·   Sm³/day", 16, MUTED)
    label(800, 163, "To reservoir", 15, BLUE, 600, "middle")
    label(969, 163, "Into well", 15, TEAL, 600, "middle")
    center = 891
    for i, c in enumerate(well["connections"]):
        y0 = 193 + 34 * i
        q = c["water_sm3_d"]
        end = center + q * 3.85
        color = BLUE if q < 0 else TEAL
        label(680, y0 + 5, f"K {c['ijk'][2]}", 15, MUTED)
        box(min(center, end), y0 - 9, abs(center - end), 18, color)
        label(
            end + (-8 if q < 0 else 8),
            y0 + 5,
            f"{abs(q):.2f}",
            15,
            color,
            600,
            "end" if q < 0 else "start",
        )
    box(center, 174, 1, 140, INK)
    label(680, 347, f"{returned:.2f} Sm³/day circulated between layers.", 16, INK, 600)
    label(680, 374, "Net water injection at the surface was zero.", 16, MUTED)

    box(36, 404, 1028, 1)
    label(36, 442, "Cumulative seawater tracer produced", 21, INK, 700)
    label(1064, 441, "Day 360   ·   Standard mL   ·   Log scale", 16, MUTED, 400, "end")
    label(36, 481, "Step selection", 15, MUTED, 600)
    label(261, 481, "GPU steps", 15, MUTED, 600, "end")
    point(849, 475, 4.5, False)
    label(940, 481, "Darcy", 15, TEAL, 700, "end")
    point(981, 475, 6)
    label(1064, 481, "Flow", 15, INK, 700, "end")
    amounts = [v for _, _, d, f in rows for v in (d, f) if v is not None]
    lo = math.log10(min(amounts)) - 0.2
    hi = math.log10(max(amounts)) + 0.2

    def position(v):
        return 295 + 502 * (math.log10(v) - lo) / (hi - lo)

    for n in range(math.floor(lo), math.ceil(hi)):
        for multiple in (1, 3):
            tick = multiple * 10**n
            if lo < math.log10(tick) < hi:
                x0 = position(tick)
                label(x0, 481, f"{tick:,}", 15, MUTED, 400, "middle")
                box(x0, 492, 1, 211)
    for i, (name, count, actual, ref) in enumerate(rows):
        y0 = 510 + i * 34 + (10 if i >= 3 else 0)
        label(36, y0 + 5, name, 16, INK, 600)
        label(261, y0 + 5, count, 16, MUTED, 400, "end")
        box(295, y0, 502, 1, "#e5edef")
        if ref is not None:
            point(position(ref), y0, 7.5)
        point(position(actual), y0, 4.5, False)
        label(940, y0 + 5, f"{actual:,.2f}", 16, TEAL, 600, "end")
        label(
            1064,
            y0 + 5,
            f"{ref:,.2f}" if ref is not None else "—",
            16,
            INK if ref else GRID,
            600,
            "end",
        )
    label(
        36,
        737,
        "Caps apply after day 252. Flow uses intermediate reports and tighter solver tolerances for the capped runs.",
        16,
        MUTED,
    )
    svg.append("</g></svg>")
    return "\n".join(svg) + "\n"


if __name__ == "__main__":
    data = [
        json.loads((OUT / f"{f}.json").read_text())
        for f in ("flow", "h100", "refined_flow")
    ]
    if (OUT / "refined_flow-4.json").exists():
        data.append(json.loads((OUT / "refined_flow-4.json").read_text()))
    (OUT / "reopen.svg").write_text(chart(*data))
