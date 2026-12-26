"""Build the speed and work-count report from paired trials, without rerunning simulators."""
import json
from statistics import median
from local import CASES
from compare import ROOT


def read(directory, case):
    return json.loads((ROOT / directory / f"{case}.json").read_text())


def paired(case):
    flow = read("flow", case)
    remote = read("darcy-flow", case)
    jutul = read("jutul", case)
    local = read("darcy", case)
    if len({series["deck_sha256"] for series in (flow, remote, jutul, local)}) != 1:
        raise ValueError(f"Input mismatch for {case}")
    if flow["cpu"] != remote["cpu"] or local["cpu"] != jutul["cpu"]:
        raise ValueError(f"CPU mismatch for {case}")
    if not (len(remote["runs"]) == len(flow["runs"]) and len(local["runs"]) == len(jutul["warm_s"])):
        raise ValueError(f"Unequal trial counts for {case}")
    return flow, remote, jutul, local


def count(d):
    if "newton" in d:
        return f"{d['steps']} / {d['newton']} / {d['linear']}"
    return f"{d['accepted_steps']} / {d['newton_iterations']} / {d['linear_iterations']}"


def render(cases):
    measurements = {case: paired(case) for case in cases}
    flow, remote, jutul, local = next(iter(measurements.values()))
    wall = [
        "# Single-thread benchmark results", "",
        "Compare each pair within its own host. Times are median elapsed seconds. "
        "The ratios divide reference time by Darcy time. The solvers use their respective default "
        "convergence criteria and adaptive timesteps. See [accuracy by date](accuracy.md) "
        "before interpreting speed differences.", "",
        "## Process time on Linux", "",
        f"For each Linux case, Darcy and Flow shared a Modal CPU worker. "
        f"We alternated solver order for {len(remote['runs'])} trials per case with result files disabled. "
        f"The builds used {flow['version']} and {remote['version']}. "
        "Reported hosts include " + ", ".join(sorted({f[0]["cpu"] for f in measurements.values()})) + ". "
        "SPE3 and SPE9 were remeasured after a change to well history at rate switches. "
        "Process times include startup, parsing and shutdown. RSS is the median peak resident memory. "
        "The raw [Flow](flow/) and [Darcy](darcy-flow/) files include kernel and user CPU time. "
        "See [the runner](../bench/flow/README.md).", "",
        "| Deck | Darcy (s) | Flow (s) | Speedup | Darcy (MiB) | Flow (MiB) |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    warm = [
        "## Fresh Rust process and warm Julia call on macOS", "",
        f"{local['cpu']}, {len(local['runs'])} trials per case. {local['rustc']}, "
        f"Julia {jutul['julia']} and JutulDarcy {jutul['jutuldarcy']}. "
        "Darcy includes process startup. JutulDarcy excludes package loading and the initial warm-up. "
        "Both include parsing. JutulDarcy retains in-memory states and summary data. "
        "Darcy computes the report values and discards them. These runs were collected at different times on the same shared host. "
        "See [Jutul notes](../bench/JUTUL.md), [Julia trials](jutul/) and [Rust trials](darcy/).", "",
        "SPE1CASE1 and SPE9 are diagnostic comparisons. JutulDarcy ignores DRSDT in the first and "
        "uses different grid connections in the second. SPE3 also has differences in initialization and idle well pressures.", "",
        "| Deck | Darcy (s) | Jutul warm (s) | Ratio | Jutul first script (s) |",
        "|---|---:|---:|---:|---:|",
    ]
    resources = [
        "## CPU and memory", "",
        "Linux CPU time is the median of user plus kernel seconds, measured with GNU time. "
        "Memory on macOS is peak RSS in MiB. Darcy reports the median across independent processes. "
        "Julia includes its runtime, loaded packages and the high-water mark over all repetitions in one process.", "",
        "| Deck | Linux Darcy CPU (s) | Flow CPU (s) | macOS Darcy (MiB) | Julia process (MiB) |",
        "|---|---:|---:|---:|---:|",
    ]
    solver = [
        "## Internal solver timers", "",
        "Each simulator defines its internal timer differently. Flow rounds to centiseconds. "
        "The short closed-grid case is sensitive to that rounding. Compilation is excluded.", "",
        "| Deck | Linux Darcy (s) | Flow (s) | macOS Darcy (s) | Jutul (s) |",
        "|---|---:|---:|---:|---:|",
    ]
    work = [
        "## Nonlinear and linear work", "",
        "Each entry lists accepted steps / Newton updates / linear iterations in one trial. "
        "The reference counts come from each simulator's own counters. Counts on failed "
        "trials, stopping rules and work per iteration may differ. The last column is the "
        "largest absolute relative component inventory error in either Darcy run.", "",
        "| Deck | Linux Darcy | Flow | macOS Darcy | Jutul | Inventory error |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for name, (f, r, j, d) in measurements.items():
        t, u = r["median_wall_s"], f["median_wall_s"]
        wall.append(f"| {name} | {t:.4f} | {u:.4f} | {u/t:.2f}× | "
                    f"{r['median_peak_rss_kib']/1024:.1f} | {f['median_peak_rss_kib']/1024:.1f} |")
        t, u = d["median_process_s"], j["median_warm_s"]
        warm.append(f"| {name} | {t:.4f} | {u:.4f} | {u/t:.2f}× | {j['cold_script_s']:.2f} |")
        cpu = [median(s["user_s"] + s["kernel_s"] for s in x["runs"]) for x in (r, f)]
        resources.append(f"| {name} | {cpu[0]:.2f} | {cpu[1]:.2f} | "
                         f"{d['median_peak_rss_bytes']/2**20:.1f} | {j['peak_rss_bytes']/2**20:.1f} |")
        solver.append(f"| {name} | {median(x['simulation_s'] for x in r['runs']):.4f} | "
                      f"{median(x['simulation_s'] for x in f['runs']):.2f} | "
                      f"{d['median_solver_s']:.4f} | {j['median_solver_s']:.4f} |")
        err = max(map(abs, r["with_output"]["darcy"]["inventory_error"] + d["with_output"]["inventory_error"]))
        work.append(f"| {name} | {count(r['runs'][0])} | {count(f['runs'][0])} | "
                    f"{count(d['runs'][0])} | {count(j)} | {err:.2e} |")
    return "\n".join(wall + [""] + warm + [""] + solver + [""] + resources + [""] + work + [""])


if __name__ == "__main__":
    order = sorted(CASES, key=lambda p: (int(p.parent.name[3:]), p.name))
    (ROOT / "timings.md").write_text(render([p.stem for p in order]))
