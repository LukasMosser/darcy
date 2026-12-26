"""Check archived process times, host RSS and matched-date errors offline."""

import argparse
import json
import math
import sys
from pathlib import Path
from statistics import median

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bench import compare
from bench.blackoil import compare as blackoil
from bench.blackoil.timings import timing
from bench.model1 import compare as model1
from bench.norne import compare_winter as winter
from bench.norne.fetch import MANIFEST
from bench.spe10.compare import DAYS as MODEL2_DAYS

ROOT = compare.ROOT
OUTPUT = ROOT / "scorecard.md"
CPU_REPORTS = {
    "SPE1CASE1": 120,
    "SPE1CASE2": 120,
    "SPE1CASE2_ACTNUM": 15,
    "SPE1CASE2_FAMII": 120,
    "SPE1CASE2_NOWELLS": 5,
    "SPE1CASE2_OILGAS": 36,
    "SPE1CASE2_SLGOF": 120,
    "SPE3CASE1": 175,
    "SPE3CASE2": 175,
    "SPE9": 90,
    model1.CASE: 800,
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(name):
    return json.loads((ROOT / f"{name}.json").read_text())


def measured(values, count=3):
    values = list(values)
    require(len(values) == count, f"Expected {count} samples, got {len(values)}")
    require(
        all(type(x) in (float, int) and math.isfinite(x) and x > 0 for x in values),
        "Nonpositive or nonfinite measurement",
    )
    return median(values)


def process(rows, key="process_s"):
    for row in rows:
        for status in ("exit_code", "returncode", "exit"):
            require(row.get(status, 0) == 0, "Failed process in benchmark")
    return (
        measured(r[key] for r in rows),
        measured(r["peak_rss_kib"] for r in rows) / 1024,
    )


def cpu_pair(a, b):
    for key in ("deck_sha256", "cpu", "arch"):
        require(a[key] and a[key] == b[key], f"CPU pairing mismatch in {key}")
    for meta in (a, b):
        require(all(r["threads"] == 1 for r in meta["runs"]), "Thread mismatch")
        elapsed, rss = process(meta["runs"], "wall_s")
        require(
            elapsed == meta["median_wall_s"]
            and rss * 1024 == meta["median_peak_rss_kib"],
            "Inconsistent CPU medians",
        )
    return a["median_wall_s"] / b["median_wall_s"], a["median_peak_rss_kib"] / b[
        "median_peak_rss_kib"
    ]


def cpu():
    times, memory, errors, work = [], [], [], []
    julia_oil = []
    for case, reports in CPU_REPORTS.items():
        d, f, mac, j = [
            read(f"{name}/{case}") for name in ("darcy-flow", "flow", "darcy", "jutul")
        ]
        duration, rss = cpu_pair(f, d)
        times.append(duration)
        memory.append(rss)
        require(
            mac["deck_sha256"] == j["deck_sha256"] == d["deck_sha256"]
            and mac["cpu"] == j["cpu"],
            f"{case} macOS pairing mismatch",
        )
        require(
            measured((row["process_s"] for row in mac["runs"]), 5)
            == mac["median_process_s"]
            and measured(j["warm_s"], 5) == j["median_warm_s"],
            f"{case} inconsistent macOS median",
        )
        left, right = [
            compare.history(ROOT / name / f"{case}.csv") for name in ("darcy", "jutul")
        ]
        require(len(left["day"]) == reports, f"Partial macOS {case}")
        julia_oil.extend(
            abs(r["final_total_error_pct"])
            for r in compare.compare(case, "jutul", left, right)
            if r["series"] == "FOPT" and r["final_total_error_pct"] is not None
        )
        for row in d["runs"]:
            blackoil.check_stats(
                case,
                "Linux",
                {"with_output": row["darcy"]},
                reports,
                cells=mac["with_output"]["active_cells"],
            )
        left, right = [
            compare.history(ROOT / name / f"{case}.csv")
            for name in ("darcy-flow", "flow")
        ]
        require(len(left["day"]) == reports, f"Partial {case}")
        rows = list(compare.compare(case, "flow", left, right))
        needed = {"BPR_1", "BGSAT_1"} if case.endswith("NOWELLS") else {"FOPR", "FGPR"}
        require(needed <= {r["series"] for r in rows}, f"Incomplete fields in {case}")
        for row in rows:
            blackoil.check_flow(row)
        errors.extend(rows)
        work.append(
            median(r["linear"] for r in d["runs"])
            > median(r["linear"] for r in f["runs"])
        )
    totals = max(
        abs(r["final_total_error_pct"])
        for r in errors
        if r["series"] in {"FOPT", "FGPT"} and r["final_total_error_pct"] is not None
    )
    bhp = max(
        (r for r in errors if r["series"].startswith("WBHP_")),
        key=lambda r: r["max_abs_error"],
    )
    return [
        "## Paired CPU runs",
        "",
        (
            f"Across [11 Linux decks](timings.md) and {sum(CPU_REPORTS.values()):,} report dates, "
            f"Darcy had lower median process time on **{sum(x > 1 for x in times)}/11** "
            f"(Flow/Darcy {min(times):.2f}–{max(times):.2f}×) and lower peak host RSS on "
            f"**{sum(x > 1 for x in memory)}/11** ({min(memory):.1f}–{max(memory):.1f}×). "
            f"Darcy used more linear iterations on {sum(work)}/11. Each pair ran on the same "
            "worker with one thread, three fresh processes per solver and output disabled."
        ),
        "",
        (
            f"The largest absolute [final oil or gas total error](accuracy.md) against Flow was "
            f"{totals:.4f}% where reported and nonzero. Peak well pressure error reached "
            f"{bhp['max_abs_error']:.2f} psi on {bhp['case']}. The macOS trials paired fresh "
            "Darcy processes with warm JutulDarcy calls, so they are excluded from the rankings. "
            f"Their largest final oil difference was {max(julia_oil):.2f}%."
        ),
    ]


def three_phase():
    out = [
        "## Three-phase H100 runs",
        "",
        (
            "Pairs show Darcy first. Process and peak host RSS compare fresh H100 processes "
            "against OPM Flow GPU. Warm times compare H100 calls against JutulDarcy CUDA. "
            "Final oil shows Darcy’s signed difference from Flow GPU and JutulDarcy CUDA, respectively."
        ),
        "",
        "| Deck | Process s | Host MiB | Warm s | Darcy CPU process s | Final oil |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for case in (*blackoil.DECK_SHA256, model1.CASE):
        root = model1.ROOT if case == model1.CASE else blackoil.ROOT
        logs, histories = {}, {}
        for name in (blackoil.CANDIDATE, *blackoil.REFERENCES):
            path = root / name / case
            meta = json.loads(path.with_suffix(".json").read_text())
            if case == model1.CASE:
                data = compare.history(path.with_suffix(".csv"))
                model1.validate(name, data, meta)
                record = model1.timing(name, meta)
            else:
                data, _ = blackoil.load(root, case, name)
                record = timing(case, name, meta)
            if name.endswith("-gpu"):
                hardware = meta["proof"]["gpu"] if name == "jutul-gpu" else meta["gpu"]
                require("H100" in hardware, f"{case} wrong accelerator")
            if not name.startswith("jutul"):
                t, record["rss"] = process(
                    meta["runs"], "process_s" if name.startswith("darcy") else "wall_s"
                )
                require(
                    t == record["median_process_s"], f"{case} process trial mismatch"
                )
            if not name.startswith("flow"):
                warm = (
                    meta["warm_s"]
                    if name.startswith("jutul")
                    else [r["wall_s"] for r in meta["warm"]]
                )
                require(
                    measured(warm) == record["median_warm_s"],
                    f"{case} warm trial mismatch",
                )
            logs[name], histories[name] = record, data
        oil = {}
        for ref in ("flow-cpu", "flow-gpu", "jutul-gpu"):
            rows = {
                r["series"]: r
                for r in blackoil.compare(
                    case, ref, histories["darcy-gpu"], histories[ref]
                )
            }
            if ref.startswith("flow"):
                for row in rows.values():
                    blackoil.check_flow(row)
            oil[ref] = rows["FOPT"]["final_total_error_pct"]
        d, f, j, cpu_run = [
            logs[x] for x in ("darcy-gpu", "flow-gpu", "jutul-gpu", "darcy-cpu")
        ]
        out.append(
            f"| {case} | {d['median_process_s']:.3f} / {f['median_process_s']:.3f} "
            f"| {d['rss']:.0f} / {f['rss']:.0f} | {d['median_warm_s']:.3f} / {j['median_warm_s']:.3f} "
            f"| {cpu_run['median_process_s']:.3f} | {oil['flow-gpu']:+.4f}% / {oil['jutul-gpu']:+.4f}% |"
        )
    return out + [
        "",
        (
            "Darcy CPU beat Darcy GPU on the four small SPE1 and SPE3 decks. "
            "The [five SPE cases](blackoil/README.md) used separate workers. "
            "[Model 1](model1/README.md) also differed in host CPU and Flow preconditioner. "
            "Times and memory use three trials. Julia retains more state and has model differences "
            "in redissolution, initialization and SPE9 geometry. Julia comparisons are diagnostic."
        ),
    ]


def waterflood():
    root = ROOT / "spe10"
    data = {
        key: compare.history(root / f"{key}.csv")
        for key in ("cuda", "b200", "flow", "flow5", "jutul")
    }
    for name, series in data.items():
        blackoil.check_days("SPE10", name, series["day"], MODEL2_DAYS)
    logs = {name: read(f"spe10/{name}") for name in ("cuda", "b200", "flow", "flow5")}
    require(
        len({m["deck_sha256"] for m in logs.values()}) == 1, "Different Model 2 decks"
    )
    for key in ("flow", "flow5"):
        m = logs[key]
        require(
            m["returncode"] == 0 and m["ranks"] == 16 and m["status"] == "completed",
            "Incomplete Model 2 MPI run",
        )
        measured([m["wall_s"]], 1)
    out = []
    for key, gpu in (("cuda", "H100"), ("b200", "B200")):
        m = logs[key]
        t, rss = process(m["trials"], "wall_s")
        require(
            t == m["wall_s"]
            and gpu in m["gpu"]
            and m["exit_code"] == 0
            and all(len(row["checkpoints"]) == len(MODEL2_DAYS) for row in m["trials"]),
            "Incomplete Model 2 run or incorrect GPU median",
        )
        rows = {
            r["series"]: r
            for r in compare.compare("SPE10", "flow5", data[key], data["flow5"])
        }
        oil, water = [rows[k]["final_total_error_pct"] for k in ("FOPT", "FWPT")]
        require(max(abs(oil), abs(water)) <= 0.1, "Model 2 cumulative regression")
        out.append(f"| {gpu} | {t:.3f} | {rss:.0f} | {oil:+.4f}% | {water:+.4f}% |")
    events = [
        json.loads(line) for line in (root / "jutul.jsonl").read_text().splitlines()
    ]
    require(
        events[-1]["event"] == "exit"
        and events[-1]["code"] == 0
        and any(e.get("active") == 1094421 for e in events)
        and any(e["event"] == "complete" and e["day"] == 2000 for e in events),
        "Incomplete Julia run",
    )
    julia = events[-1]["elapsed_s"] - events[0]["seconds"]
    return [
        "## SPE10 Model 2",
        "",
        (
            "[1,094,421 active cells](spe10/README.md), 2,000 days and 33 reports. "
            "Darcy used a two-mobile-phase specialization. Errors use 16-rank Flow with a "
            f"five-day cap ({logs['flow5']['wall_s']:.2f} s). Adaptive Flow took "
            f"{logs['flow']['wall_s']:.2f} s and 16-thread JutulDarcy took {julia:.2f} s including JIT. "
            "Each CPU reference ran once. The GPU rows use three fresh processes each. "
            "Flow's memory allocation limit cannot establish peak RSS."
        ),
        "",
        "| Darcy | Process s | Host MiB | Final oil | Final water |",
        "|---|---:|---:|---:|---:|",
        *out,
    ]


def norne():
    out = [
        "## Norne prefixes",
        "",
        (
            "Darcy / Flow, three fresh processes each. CPU pairs shared a worker. "
            "H100 runs used separate workers. The [initialization](norne/README.md) "
            "workloads differ in schedule parsing and output. On replay, Darcy targets "
            "Flow's substep endpoints. Revisions and timestep limits changed between "
            "studies, so these rows cannot establish a scaling trend."
        ),
        "",
        "| Day | Configuration | Process s | Host MiB |",
        "|---:|---|---:|---:|",
    ]

    def pair(day, path, label, d, f):
        out.append(
            f"| [{day}](norne/{path}) | {label} | {d[0]:.3f} / {f[0]:.3f} | {d[1]:.0f} / {f[1]:.0f} |"
        )

    init = read("norne/timings")
    require(init["manifest_sha256"] == MANIFEST, "Unexpected Norne input")
    pair(
        0,
        "timings.json",
        "CPU initialization",
        *(
            process([r for r in init["trials"] if r["name"] == engine])
            for engine in ("darcy", "flow")
        ),
    )
    linear = []
    for folder, day in (("history", 8), ("extended", 143), ("events", 252)):
        run = read(f"norne/{folder}/paired")
        require(
            run["manifest_sha256"] == MANIFEST
            and all(r["darcy"]["reports"][-1]["TIME"] == day for r in run["trials"]),
            "Invalid CPU prefix",
        )
        pair(
            day,
            f"{folder}/paired.json",
            "CPU replay" if "endpoints" in run else "CPU first interval",
            *(
                process([r[engine] for r in run["trials"]])
                for engine in ("darcy", "flow")
            ),
        )
        d, f = (
            measured(r[key]["linear_s"] for r in run["trials"])
            for key in ("darcy", "flow")
        )
        linear.append(d / f)

    for folder, count in (("events", 19), ("sea", 27), ("reopen", 29), ("winter", 40)):
        gpu, flow = [read(f"norne/{folder}/{key}") for key in ("h100", "flow_gpu")]
        require(
            gpu["manifest_sha256"] == flow["manifest_sha256"] == MANIFEST
            and "H100" in gpu["accelerator"]
            and "H100" in flow["gpu"],
            "Norne pairing mismatch",
        )
        run = gpu["adaptive"]
        steps = run["validation"]["reports"]
        rows = [r for r in steps if r["report"]]
        require(
            [r["TIME"] for r in rows]
            == [r["TIME"] for r in flow["reports"]]
            == list(winter.DAYS[:count]),
            "Mismatched Norne dates",
        )
        require(
            all(
                r["accepted"] == len(steps)
                and r["active"] == 44431
                and r["max_cnv"] <= 1e-4
                and r["max_balance"] <= 1e-7
                for r in run["trials"]
            ),
            "Incomplete or unconverged Norne history",
        )
        pair(
            rows[-1]["TIME"],
            f"{folder}/README.md",
            "H100 independent",
            process(run["trials"]),
            process(flow["trials"], "wall_s"),
        )
    return out + [
        "",
        (
            f"Darcy's reported CPU linear solve time was {min(linear):.2f}–{max(linear):.2f}× "
            "Flow's across the three history prefixes. Internal timer boundaries may differ."
        ),
        "",
        *winter_scores(rows, run["trials"], flow),
    ]


def winter_scores(rows, trials, flow):
    cpu_flow, julia, ref = [
        read(f"norne/winter/{name}")
        for name in ("flow", "jutul_gpu_flat", "refined_flow-4")
    ]
    require(
        cpu_flow["manifest_sha256"]
        == julia["manifest_sha256"]
        == ref["manifest_sha256"]
        == MANIFEST
        and ref["cap_days"] == 0.25
        and julia["active"] == 44431
        and "H100" in julia["gpu"]
        and julia["status"] == "complete"
        and julia["returncode"] == 0,
        "Invalid Norne reference",
    )
    out = [
        "### Norne accuracy through day 502",
        "",
        (
            "Signed final cumulative differences and peak absolute connected well pressure "
            "error use the [quarter-day Flow reference](norne/winter/refined_flow-4.json) "
            "at 40 original dates. The six-hour cap starts after day 252. "
            "Simulation times are medians of three internal timers with different scopes."
        ),
        "",
        "| Solver | Simulation s | Steps / Newton / linear | Oil | Water | Gas | SEA | Well bar |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    reference = ref["reports"]
    losses = []
    for name, data, runs in (
        ("Darcy H100", rows, trials),
        ("Flow CPU", cpu_flow["reports"], cpu_flow["with_output"]["trials"]),
        ("Flow H100", flow["reports"], flow["trials"]),
        ("JutulDarcy CUDA", julia["reports"], julia["trials"]),
    ):
        metrics = winter.measure(data, reference, tracer=name != "JutulDarcy CUDA")
        totals = metrics["relative_final"]
        errors = " | ".join(
            f"{100 * totals[k]:+.4f}%" if k in totals else "—"
            for k in ("FOPT", "FWPT", "FGPT", "FTPTSEA")
        )
        peak = max(metrics["max_connected_bhp_error_bar"].values())
        t = measured(r["simulation_s"] for r in runs)
        work = " / ".join(
            str(measured(r[k] for r in runs))
            for k in (
                "steps" if name.startswith("Flow") else "accepted",
                "newton",
                "linear",
            )
        )
        out.append(f"| {name} | {t:.3f} | {work} | {errors} | {peak:.3f} |")
        if data is rows:
            require(
                max(map(abs, totals.values())) < 0.001 and peak < 5.1,
                "Norne accuracy regression",
            )
            continue
        worse = [
            abs(a[k] - f[k]) > abs(b[k] - f[k])
            for a, b, f in zip(rows, data, reference, strict=True)
            for k in f
            if k.startswith("WBHP_") and f[k] > 0
        ]
        losses.append(f"{name} {sum(worse)}/{len(worse)}")
    cpu_s, cpu_mib = process(cpu_flow["with_output"]["trials"])
    return out + [
        "",
        (
            "Darcy used more steps and iterations. Despite its smaller peak pressure error, "
            "other solvers matched refined Flow more closely on some connected well dates "
            f"({', '.join(losses)}). This counts strict differences without a tolerance. "
            f"CPU Flow took {cpu_s:.3f} s per process with {cpu_mib:.0f} MiB peak host RSS. "
            "JutulDarcy omitted SEA and its process peak includes compilation and multiple runs. "
            "The [day 252 Julia trial](norne/events/jutul_gpu_flat.json) timed out and is excluded."
        ),
    ]


def full_history():
    report = read("norne/full/comparison")
    require(report["manifest_sha256"] == MANIFEST, "Unexpected full-history input")
    runs = report["runs"]
    lines = [
        "## Norne through day 3,312",
        "",
        (
            "[All 247 report dates](norne/full/README.md) use independent timesteps. "
            "Oil, water and gas are signed differences in cumulative production relative to CPU Flow. "
            "The GPU figures sample total device memory every 50 ms, including a common 470.19 MiB baseline."
        ),
        "",
        "| Solver | Simulation s | Process s | Host MiB | GPU MiB | Oil | Water | Gas |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for name, label in [
        ("darcy-fast", "Darcy H100, three-day cap"),
        ("darcy-adaptive", "Darcy H100, adaptive"),
        ("flow", "Flow CPU 2024.10"),
        ("flow_gpu", "Flow H100 2026.10"),
        ("jutul", "JutulDarcy CPU 0.3.10"),
    ]:
        run = runs[name]
        m = run["median_performance"] if name == "darcy-fast" else run["performance"]

        def quantity(key, m=m):
            return f"{measured([m[key]], 1):,.2f}" if key in m else "—"

        times = [
            quantity(k)
            for k in ("simulation_s", "process_s", "peak_rss_mib", "device_peak_mib")
        ]
        if "device_peak_mib" in m:
            require(
                m["device_baseline_mib"] == 470.1875, "Different GPU memory baseline"
            )
        delta = run.get("vs_flow", {}).get("relative_final")
        errors = (
            ["—"] * 3
            if not delta
            else [f"{delta[k]:+.3%}" for k in ("FOPT", "FWPT", "FGPT")]
        )
        lines.append("| " + " | ".join([label, *times, *errors]) + " |")
    lines.extend(
        [
            "",
            (
                "The three-day cap uses the median of three fresh processes. Each other row uses one run. "
                "The Julia measurement excludes compilation warm-up and uses 14 fewer cells. "
                "Output volume, controller settings, CPU hosts and physics vary. "
                "Flow GPU agrees more closely with CPU Flow on all three production totals. "
                "The [shut-in analysis](norne/pressure/README.md) separates changes of control from timestep effects."
            ),
            "",
            (
                "Additional checks cover the [Egg waterflood](egg/README.md), "
                "[two SPE10-derived sectors](scale/README.md) and [water aquifers](aquifers/README.md). "
                "Both sector GPU runs used more host memory than single-threaded Flow. "
                "Upper Ness initially missed the independent oil-rate screen. The [startup correction](scale/startup/README.md) passed it on CPU and H100."
            ),
        ]
    )
    return lines


def render():
    lines = [
        "# Archived solver comparisons",
        "",
        (
            "Darcy led OPM Flow on process time and host memory in the paired Linux SPE runs. "
            "Host memory measures median peak resident set size (RSS). "
            "GPU memory was sampled for the full Norne case. Models and solver tolerances differ "
            "and some pressure errors remain large, so leadership across all metrics is unproven."
        ),
    ]
    for section in (full_history, cpu, three_phase, waterflood, norne):
        lines.extend(["", *section()])
    return "\n".join(
        [
            *lines,
            "",
            (
                "Run `python3 bench/scorecard.py` to verify or add `--write` to regenerate. "
                "This checks archived measurements of the linked revisions. It does not time the current checkout."
            ),
            "",
        ]
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = render()
    if args.write:
        OUTPUT.write_text(result, encoding="utf-8")
    elif result != OUTPUT.read_text(encoding="utf-8"):
        raise SystemExit(
            "Stale results/scorecard.md. Check the archive before regenerating."
        )
