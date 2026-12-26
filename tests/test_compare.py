"""Run with python3 -m unittest discover -s tests."""
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from bench.compare import compare, history, same_day


class HistoryChecks(unittest.TestCase):
    def test_bad_input(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "case.csv"
            for data in (
                "day,FOPR\n", "day,day\n1,1\n", "day,FOPR\n1,2\n1,3\n",
                "day,FOPR\n2,1\n1,3\n", "day,FOPR\nnan,2\n", "day,FOPR\n1,inf\n",
                "day,FOPR\n1\n", "FOPR\n1\n"
            ):
                with self.subTest(data=data), self.assertRaises(ValueError):
                    path.write_text(data)
                    history(path)

    def test_timeline(self):
        ref = {"day": [1, 2], "FOPR": [2, 2]}
        for days in ([1], [1, 2.0000001]):
            with self.assertRaises(ValueError):
                list(compare("case", "flow", dict(ref, day=days), ref))
        self.assertTrue(same_day("SPE3CASE2", 52.14285714, 52.142849))
        self.assertFalse(same_day("SPE3CASE2", 52.14285714, 52.143))

    def test_metrics(self):
        a = {"day": [1, 4], "FOPT": [4, 6], "FWPR": [1, 0]}
        b = {"day": [1, 4], "FOPT": [1, 10], "FWPR": [0, 0]}
        total, water = compare("case", "flow", a, b)
        self.assertAlmostEqual(total["rmse"], math.sqrt(12.5))
        self.assertAlmostEqual(total["rmse_over_peak"], math.sqrt(12.5) / 10)
        self.assertEqual(total["max_abs_error"], 4)
        self.assertEqual(total["max_error_day"], 4)
        self.assertEqual(total["final_total_error_pct"], -40)
        self.assertTrue(water["zero_peak"])
        self.assertIsNone(water["rmse_over_peak"])
        self.assertAlmostEqual(water["rmse"], math.sqrt(0.5))

    def test_well_pressure_keeps_idle_reports(self):
        ref = {"day": [1, 2], "FGIR": [10, 0], "WBHP_INJ": [50, 50]}
        _, pressure = compare("SPE3CASE1", "jutul", dict(ref, WBHP_INJ=[53, 46]), ref)
        self.assertEqual(pressure["idle_reports"], 1)
        self.assertEqual(pressure["idle_bhp_rmse"], 4)
        self.assertEqual(pressure["active_bhp_rmse"], 3)
        self.assertAlmostEqual(pressure["rmse"], math.sqrt(12.5))
