"""Offline regression checks for the Egg waterflood and replay."""

import json
import math
import unittest
from statistics import median

from bench.egg import compare, prepare
from bench.egg.run import DECK_ID, ROOT


class Egg(unittest.TestCase):
    def solver_checks(self, stats, days):
        self.assertEqual(stats["active_cells"], compare.N)
        self.assertEqual(stats["report_steps"], len(days))
        self.assertGreaterEqual(stats["accepted_steps"], len(days))
        self.assertLessEqual(stats["max_cnv"], 1e-4)
        self.assertLessEqual(stats["max_balance"], 1e-7)
        self.assertTrue(all(abs(err) < 1e-6 for err in stats["inventory_error"]))
        self.assertEqual(stats["inventory_error"][2], 0)

    def test_timings_and_export(self):
        data = json.loads((ROOT / "cpu.json").read_text())
        self.assertEqual(data["archive_sha256"], prepare.ARCHIVE_ID)
        self.assertEqual(data["deck_sha256"], DECK_ID)
        self.assertEqual(data["csv_sha256"], prepare.digest(ROOT / "cpu.csv"))
        self.assertEqual(len(data["runs"]), 3)
        for record in [data["with_output"], *data["runs"]]:
            self.solver_checks(record["darcy"], compare.DAYS)
        for key in ("wall_s", "peak_rss_kib"):
            measured = [r[key] for r in data["runs"]]
            self.assertTrue(all(math.isfinite(x) and x > 0 for x in measured))
            self.assertEqual(data["median_" + key], median(measured))

    def test_all_cell_reports(self):
        for name in ("cpu", "cpu-replay"):
            doc = json.loads((ROOT / (name + "-comparison.json")).read_text())
            export = ROOT / (name + ".csv")
            self.assertEqual(doc["field_csv_sha256"], prepare.digest(export))
            self.assertEqual(doc["archive_sha256"], prepare.ARCHIVE_ID)
            self.assertEqual(doc["cell_reports"], 2226360)
            if name.endswith("replay"):
                days = [1, 4, 13, *compare.DAYS]
                stats = doc["replay"]["darcy"]
                self.solver_checks(stats, days)
                self.assertEqual(stats["accepted_steps"], 123)
                self.assertEqual(stats["rejected_steps"], 0)
            else:
                days = compare.DAYS
                self.assertNotIn("replay", doc)
            compare.field_rows(export, days)
            reports = doc["reports"]
            self.assertEqual([r["day"] for r in reports], compare.DAYS)
            for report in reports:
                for key in ("pressure_bar", "sw"):
                    block = report[key]
                    self.assertTrue(0 <= block["rmse"] <= block["max_abs"])
                    self.assertTrue(1 <= block["global_cell"] <= 25200)
            for key, value in compare.aggregate(reports).items():
                self.assertEqual(doc["errors"][key], value)
            self.assertFalse(doc["outside_limits"])
            for key, limit in compare.LIMITS.items():
                self.assertLessEqual(abs(doc["errors"][key]), limit)

    def test_conversions_and_global_ids(self):
        rows = [
            {
                "day": d,
                **dict.fromkeys((*compare.RATES, *compare.TOTALS), prepare.BBL),
                **dict.fromkeys(compare.WELLS, 400 * prepare.PSI),
            }
            for d in compare.DAYS
        ]
        ref = [
            {
                "day": d,
                **dict.fromkeys((*compare.RATES, *compare.TOTALS), 1.0),
                **dict.fromkeys(compare.WELLS, 400.0),
            }
            for d in compare.DAYS
        ]
        errors = compare.field_errors(rows, ref)
        for key in (*compare.RATES, *compare.TOTALS, "WBHP_bar"):
            self.assertAlmostEqual(errors[key], 0.0)
        with self.assertRaises(ValueError):
            compare.field_errors(rows, ref[1:])
        error = compare.cell_error([10, 8], [9, 5], [4, 501])
        self.assertEqual(error["global_cell"], 501)
        self.assertEqual(error["rmse"], math.sqrt(5))

    @unittest.skipUnless(
        prepare.ARCHIVE.is_file(),
        "run bench/egg/prepare.py to enable local input checks",
    )
    def test_local_inputs(self):
        self.assertEqual(prepare.digest(prepare.ARCHIVE), prepare.ARCHIVE_ID)
        self.assertEqual(prepare.translate().encode("ascii"), prepare.DECK.read_bytes())
        self.assertEqual(prepare.digest(prepare.DECK), DECK_ID)
        self.assertEqual(len(compare.active_cells()), compare.N)
        reference = list(compare.history(prepare.ORIGINAL))
        for name, days in (
            ("cpu", compare.DAYS),
            ("cpu-replay", [1, 4, 13, *compare.DAYS]),
        ):
            rows = compare.field_rows(ROOT / (name + ".csv"), days)
            doc = json.loads((ROOT / (name + "-comparison.json")).read_text())
            for key, value in compare.field_errors(rows, reference).items():
                self.assertEqual(doc["errors"][key], value)
