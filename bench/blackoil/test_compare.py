"""Run offline with python3 -m unittest bench.blackoil.test_compare."""

import csv
import json
import math
import unittest
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory

from bench.blackoil.compare import (
    BLOCKS,
    CANDIDATE,
    DECK_SHA256,
    PROBES,
    REFERENCES,
    check_flow,
    check_stats,
    collect,
    compare,
    load,
    schedule,
    write_results,
)


def diagnostic(case):
    return {
        "report_steps": len(schedule(case)),
        "active_cells": 9000 if case == "SPE9" else 324 if case.startswith("SPE3") else 300,
        "inventory_error": [0.0, -1e-6, 1e-6],
        "max_balance": 1e-7,
        "max_cnv": 1e-4,
    }


def fixture(root, name, case):
    directory = root / name
    directory.mkdir(exist_ok=True)
    path = directory / (case + ".csv")
    columns = [
        "FOPR",
        "FGPR",
        "FWPR",
        "FGIR",
        "FWIR",
        "FOPT",
        "FPR",
        "FGPT",
        "FWPT",
        "FGIT",
        "FWIT",
    ]
    columns += [f"{k}{i}" for i in PROBES[case[:4]] for k in BLOCKS]
    if case == "SPE9":
        columns += ["WBHP_INJE1", *(f"WBHP_PRODU{i}" for i in range(2, 27))]
    else:
        columns += ["WBHP_PROD", "WBHP_INJ"]
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["day", *columns])
        for day in schedule(case):
            writer.writerow(
                [day, *(0.0 if k.startswith(("BGSAT_", "BWSAT_")) else 1.0 for k in columns)]
            )
    meta = {"deck_sha256": DECK_SHA256[case], "with_output": diagnostic(case)}
    if name.startswith("jutul") and case == "SPE1CASE1":
        meta["unsupported_keywords"] = ["DRSDT"]
    path.with_suffix(".json").write_text(json.dumps(meta))
    return path


class Metrics(unittest.TestCase):
    def test_signed_error_and_units(self):
        a = {"day": [1, 2], "FOPT": [1.0, 12.0], "BRS_1": [0.0, 2.0], "BRV_1": [3.0, 0.0]}
        b = {"day": [1, 2], "FOPT": [4.0, 10.0], "BRS_1": [1.0, 2.0], "BRV_1": [0.0, 0.0]}
        rows = {r["series"]: r for r in compare("SPE3CASE1", "darcy-cpu", a, b)}
        total = rows["FOPT"]
        self.assertAlmostEqual(total["rmse"], math.sqrt(6.5))
        self.assertAlmostEqual(total["rmse_over_peak"], math.sqrt(6.5) / 10.0)
        self.assertEqual(total["mean_delta"], -0.5)
        self.assertEqual(total["max_error_day"], 1)
        self.assertEqual(total["delta_at_max"], -3.0)
        self.assertEqual(total["final_total_error_pct"], 20.0)
        self.assertEqual(rows["BRS_1"]["unit"], "Mscf/STB")
        self.assertEqual(rows["BRV_1"]["unit"], "STB/Mscf")
        self.assertTrue(rows["BRV_1"]["zero_peak"])
        self.assertIsNone(rows["BRV_1"]["rmse_over_peak"])

    def test_idle_pressure_included(self):
        a = {"day": [1, 2], "WBHP_INJ": [100.0, 50.0]}
        b = {"day": [1, 2], "WBHP_INJ": [104.0, 53.0], "FGIR": [10.0, 0.0]}
        (row,) = compare("SPE3CASE2", "jutul-cpu", a, b)
        self.assertAlmostEqual(row["rmse"], math.sqrt(12.5))
        self.assertEqual(row["active_bhp_rmse"], 4.0)
        self.assertEqual(row["idle_bhp_rmse"], 3.0)
        self.assertEqual(row["idle_reports"], 1)

    def test_flow_limits(self):
        for field, diff in [
            ("FOPR", 0.006),
            ("FWIR", 0.016),
            ("WBHP_INJ", 61.0),
            ("BGSAT_1", 0.021),
            ("FGPT", -0.006),
        ]:
            a = {"day": [1], field: [1.0 + diff]}
            b = {"day": [1], field: [1.0]}
            (row,) = compare("SPE1CASE1", "flow-gpu", a, b)
            with self.subTest(series=field), self.assertRaises(ValueError):
                check_flow(row)

    def test_diagnostics(self):
        stats = diagnostic("SPE9")
        check_stats("SPE9", "darcy-cpu", {"with_output": {"darcy": stats}}, 90)
        for key, value in [
            ("max_cnv", math.nan),
            ("max_balance", 2e-7),
            ("inventory_error", [0.0, 0.0]),
            ("inventory_error", [0.0, -1e-5, 0.0]),
            ("active_cells", 1),
            ("report_steps", 89),
        ]:
            with self.subTest(key=key), self.assertRaises(ValueError):
                check_stats("SPE9", CANDIDATE, {"with_output": {**stats, key: value}}, 90)


class Coverage(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_complete_matrix_and_daily_output(self):
        for name in (CANDIDATE, *REFERENCES):
            for case in DECK_SHA256:
                fixture(self.root, name, case)
        groups, missing = collect(self.root)
        self.assertFalse(missing)
        self.assertEqual(len(groups), 25)
        self.assertEqual(sum(len(a["day"]) for _, a, _ in groups.values()), 3400)
        rows, _, _ = groups["SPE1CASE1", "jutul-gpu"]
        self.assertIn("DRSDT", rows[0]["notes"])
        output, daily = self.root / "summary.csv", self.root / "daily.csv"
        pair = ("SPE3CASE1", "darcy-cpu")
        _, a, b = groups[pair]
        a["BRV_304"][0] = 0.5
        rows = list(compare(*pair, a, b))
        n = write_results({pair: (rows, a, b)}, output, daily)
        self.assertEqual(n, len(rows))
        with daily.open() as stream:
            dates = list(csv.DictReader(stream))
        self.assertEqual(len(dates), n * 175)
        self.assertEqual(next(r["delta"] for r in dates if r["series"] == "BRV_304"), "-0.5")

    def test_absent_and_truncated_runs(self):
        path = fixture(self.root, CANDIDATE, "SPE1CASE1")
        companion = fixture(self.root, "flow-cpu", "SPE1CASE1")
        with self.assertRaisesRegex(ValueError, "Missing histories"):
            collect(self.root)
        groups, missing = collect(self.root, allow_partial=True)
        self.assertEqual(len(groups), 1)
        self.assertEqual(len(missing), 28)
        unfinished = self.root / "flow-gpu"
        unfinished.mkdir()
        (unfinished / companion.name).write_bytes(companion.read_bytes())
        self.assertIn("flow-gpu/SPE1CASE1 (json)", collect(self.root, True)[1])
        # Identical truncation in both files must still fail.
        for file in (path, companion):
            file.write_text("\n".join(file.read_text().splitlines()[:-1]) + "\n")
        with self.assertRaisesRegex(ValueError, "119 reports"):
            collect(self.root, allow_partial=True)

    def test_matching_fractional_days_and_bad_input(self):
        case, name = "SPE3CASE2", "flow-gpu"
        path = fixture(self.root, name, case)
        text = path.read_text()
        path.write_text(text.replace("52.14285714,", "52.142849,", 1))
        self.assertEqual(load(self.root, case, name)[0]["day"][0], Decimal("52.142849"))
        for data in [
            text.replace("52.14285714,", "52.143,", 1),
            text.replace("FOPR", "OTHER"),
            text.replace(",1.0,", ",NaN,", 1),
        ]:
            path.write_text(data)
            with self.assertRaises(ValueError):
                load(self.root, case, name)
        path.write_text(text)
        path.with_suffix(".json").write_text('{"deck_sha256":"wrong"}')
        with self.assertRaisesRegex(ValueError, "input hash"):
            load(self.root, case, name)

    def test_invalid_saturation_sum(self):
        path = fixture(self.root, CANDIDATE, "SPE9")
        path.write_text(path.read_text().replace(",0.0,", ",0.5,", 1))
        with self.assertRaisesRegex(ValueError, "invalid saturations"):
            load(self.root, "SPE9", CANDIDATE)


if __name__ == "__main__":
    unittest.main()
