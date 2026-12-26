"""Render gas histories from the three complete GPU result sets. No plotting packages needed."""

import sys
from html import escape
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from bench.blackoil.compare import ROOT, load

SOLVERS = {
    "darcy-gpu": ("Darcy CUDA", "#006c66"),
    "flow-gpu": ("OPM Flow GPU", "#ad4d00"),
    "jutul-gpu": ("JutulDarcy GPU", "#5942a6"),
}
# Each column shares its day axis. Both saturation panels use the same scale.
CASES = {
    "SPE1CASE1": ((0, 1000, 2000, 3000, 3650), "BGSAT_300"),
    "SPE3CASE1": ((0, 1500, 3000, 4500, 5475), "BRS_304"),
    "SPE9": ((0, 225, 450, 675, 900), "BGSAT_289"),
}
INK, MUTED, GRID = "#172f46", "#405971", "#d9e3ea"


def render(data):
    """Return an accessible SVG using only values from supplied report histories."""
    curves, elements = [], []
    width, height = 318, 152
    title = "Gas rates and reservoir response"
    note = (
        "JutulDarcy skips the limit on gas redissolution (DRSDT) in SPE1CASE1 "
        "and interpolates SPE9 layer depths at grid nodes."
    )

    def label(x, y, text, size=15, fill=MUTED, anchor="start", weight=400):
        elements.append(
            f'<text x="{x:g}" y="{y:g}" font-size="{size}" text-anchor="{anchor}" '
            f'fill="{fill}" font-weight="{weight}">{escape(str(text))}</text>'
        )

    def rule(x, y, dx, dy=0, color=GRID):
        elements.append(f'<path d="M{x:g} {y:g}l{dx:g} {dy:g}" stroke="{color}"/>')

    def line(solver, points, description):
        _, color = SOLVERS[solver]
        stroke = 'stroke-width="3"'
        if solver == "jutul-gpu":
            stroke = 'stroke-width="2.8" stroke-dasharray="8 6"'
        elif solver == "flow-gpu":
            stroke = 'stroke-width="1.8"'
        path = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
        elements.append(
            f'<polyline points="{path}" fill="none" stroke="{color}" {stroke}>'
            f"<title>{escape(description)}</title></polyline>"
        )

    def marker(x, y):
        color = SOLVERS["flow-gpu"][1]
        elements.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3.5" stroke="{color}" '
            'stroke-width="2.1" fill="white"/>'
        )

    def panel(case, left, top, keys, heading, units, scale, ticks, bottom):
        days, _ = CASES[case]

        def x(day):
            return left + width * float(day) / days[-1]

        def y(value):
            return top + height * (1 - value / ticks[-1])

        label(left, top - 19, heading, 17, INK, weight=600)
        label(left + width, top - 19, units, 15, anchor="end")
        for value in ticks:
            rule(left, y(value), width, color=GRID if value else "#869cad")
            label(left - 11, y(value) + 5, f"{value:g}", 15, anchor="end")
        for day in days:
            rule(x(day), y(0), 0, 5, "#869cad")
            if bottom:
                label(x(day), y(0) + 23, f"{day:,}", 15, anchor="middle")
        for key in keys:
            # Draw all observations. Open circles keep Flow visible even
            # where the two other lines coincide with it at this resolution.
            for solver in ("flow-gpu", "darcy-gpu", "jutul-gpu"):
                source = data[solver][case]
                values = [v * scale for v in source[key]]
                if min(values) < -1e-8 or max(values) > ticks[-1] + 1e-8:
                    raise ValueError(f"{case} {solver} {key} outside plot bounds")
                points = [(x(day), y(v)) for day, v in zip(source["day"], values, strict=True)]
                desc = (
                    f"{case} {SOLVERS[solver][0]} {key} ranges from {min(values):.4g} "
                    f"to {max(values):.4g} {units}."
                )
                line(solver, points, desc)
                curves.append(desc)
                if solver == "flow-gpu":
                    flow = points
            for i in range(13):
                marker(*flow[round(i * (len(flow) - 1) / 12)])
        if "FGIR" in keys:
            field = data["darcy-gpu"][case]
            label(left + 5, y(field["FGPR"][0] * scale) - 10, "Production", 14, INK)
            label(left + 5, y(field["FGIR"][0] * scale) + 20, "Injection", 14, INK)

    label(28, 40, title, 26, INK, weight=700)
    for solver, left in zip(SOLVERS, (570, 756, 966), strict=True):
        name = SOLVERS[solver][0]
        line(solver, [(left, 32), (left + 40, 32)], name)
        if solver == "flow-gpu":
            marker(left + 20, 32)
        label(left + 50, 38, name, 16, INK)
    rule(28, 64, 1144)
    for i, (case, (_, probe)) in enumerate(CASES.items()):
        left = 63 + i * 390
        label(left, 102, case, 21, INK, weight=700)
        reports = len(data["darcy-gpu"][case]["day"])
        label(left + width, 101, f"{reports} reports", 15, anchor="end")
        if case == "SPE3CASE1":
            panel(
                case,
                left,
                154,
                ("FGPR", "FGIR"),
                "Gas rates",
                "MMscf/d",
                0.001,
                (0, 2, 4, 6, 8),
                False,
            )
            panel(
                case,
                left,
                376,
                (probe,),
                "Solution GOR · cell 304",
                "Mscf/STB",
                1,
                (0, 0.8, 1.6, 2.4, 3.2),
                True,
            )
        else:
            panel(
                case,
                left,
                154,
                ("FGPR",),
                "Gas production",
                "MMscf/d",
                0.001,
                (0, 45, 90, 135, 180),
                False,
            )
            panel(
                case,
                left,
                376,
                (probe,),
                f"Gas saturation · cell {probe.split('_')[1]}",
                "%",
                100,
                (0, 5, 10, 15, 20, 25),
                True,
            )
    label(600, 583, "Simulation day", 16, INK, "middle", 600)
    rule(28, 602, 1144)
    label(
        28,
        629,
        "Lines connect all report dates. Open circles mark selected Flow values so overlapping curves remain visible.",
    )
    label(28, 653, note)

    desc = (
        "Three columns show rates in million standard cubic feet per day above the cell histories. "
        "Saturation is a percentage of pore volume. Solution GOR is the dissolved gas to oil ratio. "
        + note
        + " "
        + " ".join(curves)
    )
    return "\n".join(
        [
            (
                '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1200 676" width="1200" height="676" '
                'role="img" aria-labelledby="title description">'
            ),
            f'<title id="title">{title} on SPE1CASE1, SPE3CASE1 and SPE9</title>',
            f'<desc id="description">{escape(desc)}</desc>',
            '<rect width="1200" height="676" fill="white"/>',
            '<g font-family="DejaVu Sans, Arial, sans-serif" stroke-linejoin="round">',
            *elements,
            "</g></svg>",
            "",
        ]
    )


def plot(root=ROOT):
    data = {s: {case: load(root, case, s)[0] for case in CASES} for s in SOLVERS}
    (root / "gas.svg").write_text(render(data), encoding="utf-8")


if __name__ == "__main__":
    try:
        plot()
    except (OSError, ValueError, KeyError) as err:
        raise SystemExit(f"Cannot plot gas histories. {err}") from err
