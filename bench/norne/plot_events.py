"""Draw Norne well events and matched H100 comparisons from archived JSON."""

import json
from pathlib import Path
from xml.sax.saxutils import escape

OUT = Path(__file__).resolve().parents[2] / "results/norne/events"
INK, MUTED, GRID = "#112c40", "#425d70", "#d9e3e6"
TEAL, BLUE = "#007d77", "#356fa5"
ORANGE, PALE = "#a0500d", "#fff1da"


def chart():
    cuda = json.loads((OUT / "h100.json").read_text())
    flow = json.loads((OUT / "flow.json").read_text())["substeps"]
    gpu = cuda["gpu"]["validation"]["reports"]
    if [r["TIME"] for r in gpu] != [r["TIME"] for r in flow]:
        raise ValueError("Expected matched Flow and Darcy substep endpoints")
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="756" viewBox="0 0 1100 756" role="img" aria-labelledby="title desc">',
        '<title id="title">Norne ATW 2013 through day 252</title>',
        '<desc id="desc">H100 simulation times for host versus GPU Newton updates and two timestep controllers. B-4H and D-4H remain shut until day 168 and day 220 respectively. Circles mark the Flow rates at the end of each Darcy step.</desc>',
        '<rect width="1100" height="756" fill="white"/>',
        '<g font-family="Helvetica Neue, Arial, sans-serif">',
    ]

    def label(x, y, text, size=16, color=INK, weight=400, anchor="start"):
        svg.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" fill="{color}">{escape(text)}</text>'
        )

    def box(x, y, width, height, color=GRID):
        svg.append(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{width:.2f}" height="{height:.2f}" fill="{color}"/>'
        )

    def point(x, y):
        svg.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3.8" fill="white" stroke="{INK}" stroke-width="2"/>'
        )

    def times(mode):
        return cuda[mode]["medians"]

    def steps(mode):
        return cuda[mode]["validation"]["accepted"]

    label(36, 41, "Norne   /   6 November 1997 – 16 July 1998", 25, INK, 700)
    label(1064, 40, "44,431 ACTIVE CELLS", 15, TEAL, 700, "end")
    box(36, 61, 1028, 1)
    label(36, 95, "H100 simulation time", 21, INK, 700)
    trials = len(cuda["gpu"]["trials"])
    label(
        1064,
        95,
        f"Median of {trials} runs per mode   ·   Excludes setup",
        16,
        MUTED,
        400,
        "end",
    )
    modes = ("assembly", "gpu", "legacy", "adaptive")
    width = 228 / max(times(m)["simulation_s"] for m in modes)

    def bar(x, y, name, mode, color):
        duration = times(mode)["simulation_s"]
        label(x, y + 5, name)
        box(x + 165, y - 9, width * duration, 18, color)
        label(x + 175 + width * duration, y + 5, f"{duration:.3f} s", 16, INK, 600)

    label(36, 137, f"Newton updates   ·   {steps('gpu')} matched steps", 17, INK, 600)
    bar(36, 171, "Host updates", "assembly", BLUE)
    bar(36, 206, "GPU updates", "gpu", TEAL)
    host, device = [times(m)["update_s"] * 1000 for m in modes[:2]]
    label(
        36,
        248,
        f"Update stage alone fell from {host:.1f} to {device:.1f} ms",
        16,
        TEAL,
        600,
    )
    box(550, 119, 1, 137)
    label(580, 137, "Timestep selection   ·   GPU updates", 17, INK, 600)
    bar(580, 171, f"Legacy, {steps('legacy')} steps", "legacy", BLUE)
    bar(580, 206, f"Adaptive, {steps('adaptive')} steps", "adaptive", TEAL)
    change = 100 * (1 - steps("adaptive") / steps("legacy"))
    label(
        580,
        248,
        f"{change:.0f}% fewer accepted steps with adaptive control",
        16,
        TEAL,
        600,
    )

    box(36, 279, 1028, 1)
    label(36, 318, "Oil production after shut-ins", 21, INK, 700)
    box(709, 310, 32, 3, TEAL)
    label(752, 317, "Darcy GPU", 16)
    point(884, 311)
    label(898, 317, "OPM Flow", 16)
    label(
        36,
        350,
        "Standard m³/day   ·   End-of-step rates over matched intervals",
        16,
        MUTED,
    )

    left, right = 178, 1048

    def x(day):
        return left + (right - left) * (day - 143) / (252 - 143)

    def profile(well, start, reopen, base):
        key = "WOPR_" + well
        rows = [
            (a["TIME"], a[key], b[key])
            for a, b in zip(gpu, flow, strict=True)
            if a["TIME"] > start
        ]
        error = max(abs(a - b) for _, a, b in rows)
        if next(t for t, a, b in reversed(rows) if a == b == 0) != reopen:
            raise ValueError(f"Unexpected last shut-in endpoint for {well}")

        def y(rate):
            return base - 124 * rate / 6000

        label(36, base - 53, well, 20, INK, 700)
        box(x(start), y(6000), x(reopen) - x(start), 124, PALE)
        for rate in (0, 3000, 6000):
            label(left - 14, y(rate) + 5, f"{rate:,}", 15, MUTED, 400, "end")
            box(left, y(rate), right - left, 1, GRID if rate else MUTED)
        label(
            (x(start) + x(reopen)) / 2,
            base - 87,
            f"Shut for {reopen - start} days",
            15,
            ORANGE,
            600,
            "middle",
        )
        if start > 143:
            label(
                (left + x(start)) / 2,
                base - 87,
                f"{well} enters the schedule on day {start}",
                15,
                MUTED,
                400,
                "middle",
            )
        # Each value is the final rate for (previous endpoint, current endpoint].
        path = f"M{x(start):.2f},{base}"
        for day, actual, _ in rows:
            path += f" V{y(actual):.2f} H{x(day):.2f}"
        svg.append(
            f'<path d="{path}" fill="none" stroke="{TEAL}" stroke-width="3.5" stroke-linejoin="round"/>'
        )
        for day, _, ref in rows:
            point(x(day), y(ref))
        return error

    b = profile("B-4H", 143, 168, 506)
    d = profile("D-4H", 201, 220, 671)
    label(
        36,
        736,
        f"Largest absolute rate difference   ·   B-4H  {b:.2f}   /   D-4H  {d:.2f} standard m³/day",
        16,
        MUTED,
    )
    for day in (143, 152, 168, 176, 188.5, 201, 207, 220, 229, 237, 244.5, 252):
        box(x(day), 675, 1, 5, MUTED)
        label(x(day), 701, str(day), 15, MUTED, 400, "middle")
    label(right, 736, "Elapsed days", 16, MUTED, 400, "end")
    svg.append("</g></svg>")
    (OUT / "events.svg").write_text("\n".join(svg) + "\n")


if __name__ == "__main__":
    chart()
