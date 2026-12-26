"""Verify the complete SPE10 model 2 timelines and compare their FIELD summaries."""
import csv
import json
import math
from pathlib import Path

ROOT = Path("results/spe10")
DAYS = [1, 3, 6, 10, 15, 20, 30, 40, 60, 80, 110, 140, 170, 200, 250, 300, *range(400, 2001, 100)]
VECTORS = ["FOPR", "FWPR", "FWIR", "FOPT", "FWPT", "FWIT", "FPR", "WBHP_WI01",
           *(f"{key}_OP0{w}" for key in ("WOPR", "WWPR", "WBHP") for w in range(1, 5))]


def history(name):
    with (ROOT / f"{name}.csv").open(newline="") as f:
        rows = [{key: float(value) for key, value in row.items()} for row in csv.DictReader(f)]
    if len(rows) != len(DAYS) or any(abs(day - r["day"]) > 1e-6 for day, r in zip(DAYS, rows)):
        raise ValueError(f"{name}: expected all 33 original report dates")
    for row in rows:
        if not all(math.isfinite(x) for x in row.values()) or not set(VECTORS) <= row.keys():
            raise ValueError(f"{name}: invalid or missing fields on day {row['day']}")
    for key in ("FOPT", "FWPT", "FWIT"):
        if any(b[key] < a[key] for a, b in zip(rows, rows[1:])):
            raise ValueError(f"{name}: decreasing cumulative production or injection in {key}")
    return rows


def wall_time(name):
    if name == "jutul":
        events = [json.loads(line) for line in (ROOT / "jutul.jsonl").read_text().splitlines()]
        if (events[-1].get("code") != 0 or events[-1]["event"] != "exit"
                or not any(e["event"] == "complete" and abs(e["day"] - 2000) < 1e-6 for e in events)
                or not any(e.get("active") == 1094421 for e in events)):
            raise ValueError("JutulDarcy run incomplete")
        # The driver starts a monotonic clock before fetching. Remove only
        # the fetch stage so Julia startup and JIT compilation are included.
        return events[-1]["elapsed_s"] - events[0]["seconds"]
    data = json.loads((ROOT / f"{name}.json").read_text())
    if name in ("cuda", "b200"):
        if data.get("exit_code") != 0:
            raise ValueError("GPU run incomplete")
    elif data.get("status") != "completed" or data["returncode"]:
        raise ValueError(f"{name} run incomplete")
    return data["wall_s"]


def errors(name, rows, reference):
    for key in VECTORS:
        delta = [r[key] - ref[key] for r, ref in zip(rows, reference, strict=True)]
        peak = max(abs(r[key]) for r in reference)
        rmse = math.sqrt(math.fsum(x*x for x in delta) / len(delta))
        end = reference[-1][key]
        yield dict(reference=name, series=key, rmse=rmse, peak_normalized_rmse_pct=100*rmse/peak if peak else "",
                   max_absolute=max(map(abs, delta)), final_reference=end, final_cuda=rows[-1][key],
                   final_difference=delta[-1], final_difference_pct=100*delta[-1]/end if end else "")


def checked_gpu(name):
    meta = json.loads((ROOT / f"{name}.json").read_text())
    if meta["deck_sha256"] != json.loads((ROOT / "flow.json").read_text())["deck_sha256"]:
        raise ValueError(f"{name}: input deck mismatch")
    times = sorted(t["wall_s"] for t in meta["trials"])
    if times[len(times) // 2] != wall_time(name):
        raise ValueError(f"{name}: invalid median time")
    rows = history(name)
    for trial in meta["trials"]:
        suffix = "" if trial["trial"] == meta["trial"] else "-" + str(trial["trial"])
        case = name + suffix
        sample = history(case)
        if trial["exit_code"] or len(trial["checkpoints"]) != len(DAYS):
            raise ValueError(f"{case} run incomplete")
        for r in sample:
            if r["mb"] > 5e-9 or r["cnv"] > 0.01 or r["bad_pv_fraction"] > 1e-4:
                raise ValueError(f"{case} convergence thresholds exceeded")
            if max(abs(r[k]) for k in ("oil_error", "water_error")) > 1e-5:
                raise ValueError(f"{case} inventory drift exceeds 1e-5 of initial inventory")
            for key in ("FOPR", "FWPR"):
                total = sum(r[f"W{key[1:]}_OP0{w}"] for w in range(1, 5))
                if abs(total - r[key]) > 1e-6:
                    raise ValueError(f"{case} {key} does not match well totals")
    print(f"{name} process times {times}")
    return rows


def compare():
    result = []
    for candidate in ("cuda", "b200"):
        if candidate == "b200" and not (ROOT / "b200.json").exists():
            continue
        rows = checked_gpu(candidate)
        runtime = wall_time(candidate)
        for name in ("flow", "flow5", "jutul"):
            duration = wall_time(name)
            print(f"{name:<11} {duration:8.3f} seconds, {duration/runtime:.2f}x {candidate} time")
            metrics = list(errors(name, rows, history(name)))
            if name == "flow5":
                for v in metrics:
                    key = v["series"]
                    if key in ("FOPT", "FWPT", "FWIT") and abs(v["final_difference_pct"]) > 0.1:
                        raise ValueError(f"{candidate} cumulative {key} differs by over 0.1%")
                    if key in ("FOPR", "FWPR", "FWIR") and v["peak_normalized_rmse_pct"] > 0.25:
                        raise ValueError(f"{candidate} {key} RMSE exceeds 0.25% of peak")
                    if (key == "FPR" or key.startswith("WBHP_")) and v["rmse"] > 5:
                        raise ValueError(f"{candidate} {key} RMSE exceeds 5 psi")
            result.extend(dict(candidate=candidate, **m) for m in metrics)
            for v in metrics[:8]:
                print(f'  {v["series"]:<10} RMSE {v["rmse"]:10.4f}  final difference {v["final_difference_pct"]:+.4f}%')
    path = ROOT / "comparison.csv"
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(result[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(result)


if __name__ == "__main__":
    compare()
