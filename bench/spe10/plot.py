"""Regenerate the static figure from complete, validated histories."""
from compare import ROOT, DAYS, history, wall_time

CASES = [
    ("b200", "Darcy B200", "#08796e"),
    ("cuda", "Darcy H100", "#22a895"),
    ("flow", "Flow adaptive", "#ac5a10"),
    ("flow5", "Flow 5-day cap", "#68798f"),
    ("jutul", "JutulDarcy", "#5550ad"),
]
INK = "#1c3043"
DIM = "#465d74"


def plot():
    rows = {k: history(k) for k, _, _ in CASES}
    seconds = {k: wall_time(k) for k, _, _ in CASES}
    items = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1180 460" width="1180" height="460">',
             '<title>SPE10 model 2 runtime and cumulative oil comparison</title>',
             '<rect width="1180" height="460" fill="white"/>',
             '<g font-family="DejaVu Sans, Arial, sans-serif">']

    def label(x, y, value, size=16, color=INK, align="start", weight=400):
        items.append(f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{align}" '
                     f'fill="{color}" font-weight="{weight}">{value}</text>')

    label(30, 41, "SPE10 model 2", 26, weight=700)
    label(1150, 40, "1,094,421 active cells   /   2,000 days   /   33 reports", 17, DIM, "end")
    label(30, 91, "Process wall time", 20, weight=700)
    label(30, 117, "Seconds, including deck and solver initialization", 15, DIM)
    for i, (key, name, color) in enumerate(CASES):
        y = 154 + 47*i
        width = 300*seconds[key]/max(seconds.values())
        label(30, y+7, name)
        items.append(f'<rect x="181" y="{y-12}" width="{width:.2f}" height="23" fill="{color}"/>')
        label(191+width, y+6, f"{seconds[key]:,.1f}", 16, color, weight=700)
    label(30, 409, "GPU times are medians of three fresh processes.", 15, DIM)
    label(30, 432, "Each CPU run used 16 cores on Modal.", 15, DIM)
    label(608, 91, "Cumulative oil difference", 20, weight=700)
    label(608, 117, "Thousand STB relative to Flow with a 5-day cap", 15, DIM)
    scale_x = lambda d: 667 + 464*d/2000
    scale_y = lambda d: 194 - 4.3*d
    for v in (10, 0, -10, -20, -30, -40):
        y = scale_y(v)
        items.append(f'<path d="M667 {y}h464" stroke="{"#8392a2" if v==0 else "#dde4eb"}"/>')
        label(653, y+5, str(v), 14, DIM, "end")
    for day in range(0, 2001, 500):
        label(scale_x(day), 391, str(day), 14, DIM, "middle")
    label(897, 419, "Simulation day", 15, DIM, "middle")
    for key, _, color in CASES:
        if key in ("cuda", "flow5"):
            continue
        pts = []
        for day, row, ref in zip(DAYS, rows[key], rows["flow5"], strict=True):
            diff = (row["FOPT"] - ref["FOPT"])/1000
            if not -40 <= diff <= 10:
                raise ValueError("Expand plot range")
            pts.append(f"{scale_x(day):.2f},{scale_y(diff):.2f}")
        items.append(f'<polyline points="{" ".join(pts)}" stroke="{color}" fill="none" stroke-width="3"/>')
    label(1130, 177, "Darcy (both GPUs)", 14, CASES[0][2], "end", 700)
    items.append("</g></svg>")
    (ROOT / "comparison.svg").write_text("\n".join(items)+"\n")


if __name__ == "__main__":
    plot()
