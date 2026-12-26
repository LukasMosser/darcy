"""Write the first-interval timing and completion chart from archived measurements."""

import json
from pathlib import Path

OUT = Path(__file__).resolve().parents[2] / "results/norne/history"
INK = "#112c40"
MUTED = "#425d70"
LIGHT = "#d9e3e6"
TEAL = "#007d77"
BLUE = "#356fa5"


def chart():
    paired, cuda, flow = [
        json.loads((OUT / name).read_text())
        for name in ("paired.json", "h100.json", "flow.json")
    ]
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="643" viewBox="0 0 1100 643" role="img" aria-labelledby="title desc">',
        '<title id="title">Norne ATW 2013 from 6 to 14 November 1997</title>',
        '<desc id="desc">Paired CPU wall times and GPU acceleration. Darcy and Flow nearly coincide at the eight oil connections of each well. B-2H has internal crossflow.</desc>',
        '<rect width="1100" height="643" fill="white"/>',
        '<g font-family="Helvetica Neue, Arial, sans-serif">',
    ]

    def label(x, y, text, size=16, fill=INK, weight=400, anchor="start"):
        svg.append(
            f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" fill="{fill}">{text}</text>'
        )

    def box(x, y, w, h, color=LIGHT):
        svg.append(
            f'<rect x="{x:.2f}" y="{y}" width="{w:.2f}" height="{h}" fill="{color}"/>'
        )

    def marker(x, y):
        svg.append(
            f'<circle cx="{x:.2f}" cy="{y}" r="4.8" stroke="{INK}" stroke-width="2" fill="white"/>'
        )

    label(36, 40, "Norne   /   6–14 November 1997", 25, INK, 700)
    label(1062, 39, "44,431 ACTIVE CELLS", 14, TEAL, 700, "end")
    box(36, 59, 1026, 1)
    label(36, 90, "End-to-end time", 19, INK, 700)
    label(
        220, 90, "Seconds per process, median of three trials on each host", 16, MUTED
    )
    for x, heading, first, second in [
        (
            36,
            "AMD host   ·   One CPU core",
            ("Flow", paired["medians"]["flow"], MUTED),
            ("Darcy", paired["medians"]["darcy"], BLUE),
        ),
        (
            570,
            "Intel host   ·   One thread with optional H100",
            ("Darcy CPU", cuda["cpu"]["medians"], BLUE),
            ("Darcy GPU", cuda["gpu"]["medians"], TEAL),
        ),
    ]:
        label(x, 129, heading, 17, INK, 600)
        for y, (name, data, color) in zip([158, 193], [first, second], strict=True):
            value = data["process_s"]
            label(x, y + 5, name, 16)
            box(x + 105, y - 9, value * 46, 18, color)
            label(x + 115 + value * 46, y + 5, f"{value:.3f} s", 16, INK, 600)
        speed = first[1]["process_s"] / second[1]["process_s"]
        label(x + 105, 233, f"{speed:.2f}× faster end to end", 16, TEAL, 600)
    box(36, 260, 1026, 1)
    label(36, 294, "Day 8 oil rates by completion", 19, INK, 700)
    label(340, 294, "Standard m³/day", 16, MUTED)
    box(800, 282, 23, 12, TEAL)
    label(831, 294, "Darcy GPU")
    marker(959, 288)
    label(974, 294, "Flow")
    rows = cuda["gpu"]["default"]["completions"]
    for x, well, heading, lo, hi in [
        (36, "D-1H", "Producer", 0, 2400),
        (570, "B-2H", "Zero net production", -4, 9),
    ]:
        label(x, 334, f"{well}    /    {heading}", 17, INK, 600)
        label(x, 360, "I, J, K", 14, MUTED)
        data = flow["default"]["wells"][well]["connections"]

        def pos(v, x=x, lo=lo, hi=hi):
            return x + 99 + (v - lo) / (hi - lo) * 304

        box(pos(0), 366, 1, 207, INK)
        for i, row in enumerate(data):
            ijk = row["ijk"]
            d = next(r for r in rows if r["well"] == well and r["ijk"] == ijk)["rates"][
                0
            ]
            y = 379 + i * 26
            label(x, y + 5, ", ".join(map(str, ijk)), 15, MUTED)
            box(min(pos(d), pos(0)), y - 6, abs(pos(d) - pos(0)), 12, TEAL)
            marker(pos(row["oil_sm3_d"]), y)
            label(x + 488, y + 5, f"{d:,.2f}".replace("-", "−"), 15, INK, 500, "end")
        label(pos(0), 358, "0", 14, MUTED, 400, "middle")
        label(x + 488, 358, "Darcy", 14, MUTED, 400, "end")
    box(36, 593, 1026, 1)
    label(
        36,
        621,
        "Negative rates indicate flow back into the reservoir. Completion coordinates are one-based.",
        15,
        MUTED,
    )
    svg.append("</g></svg>")
    (OUT / "history.svg").write_text("\n".join(svg) + "\n")


if __name__ == "__main__":
    chart()
