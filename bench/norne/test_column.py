"""The OPM connection residual is an unstable estimator of stagnant density."""

import json
import unittest

from bench.norne import column


class Column(unittest.TestCase):
    def setUp(self):
        self.cases = json.loads(column.OUTPUT.read_text())

    def test_predict_all_heads_before_comparing_with_darcy(self):
        comparison = column.verify(self.cases)
        self.assertGreater(comparison["raw_peak_bar"], 10)
        self.assertLess(comparison["retained_gas_peak_bar"], 0.001)
        for case in self.cases.values():
            report = case["result"]
            self.assertEqual(len(report["predictions"]), 27)
            self.assertLess(report["max_abs_bar"], 1e-4)
            self.assertLess(report["max_relative_gas_residual"], 1e-6)
            self.assertEqual(column.diagnose(case), report)

    def test_one_step_lag_during_the_pressure_jump(self):
        predictions = self.cases["default"]["result"]["predictions"]
        before, after = [x for x in predictions if x["from_day"] in (417.0, 417.25)]
        self.assertAlmostEqual(before["predicted_head_bar"], 12.95639, places=4)
        self.assertAlmostEqual(after["predicted_head_bar"], 2.51965, places=4)
        self.assertLess(before["relative_gas_residual"], 1e-12)
        self.assertLess(after["relative_gas_residual"], 1e-7)

    def test_arbitrarily_small_residual_can_select_a_different_phase(self):
        pure = column.density(280.0, [0.0, 0.0, 0.0])
        self.assertLess(pure, 200.0)
        for magnitude in (1.0, 1e-16, 1e-32):
            self.assertGreater(column.density(280.0, [0.0, magnitude, 0.0]), 990.0)
            self.assertAlmostEqual(column.density(280.0, [0.0, 0.0, -magnitude]), pure)
        for p in (100, 500, float("nan")):
            with self.assertRaises(ValueError):
                column.density(p, [0.0, 1.0, 0.0])

    def test_missing_report_and_rate_mismatch(self):
        case = self.cases["refined"]
        case["rows"][5]["connections"][1]["rates_sm3_d"][2] += 1
        with self.assertRaisesRegex(ValueError, "connection rates"):
            column.verify(self.cases)
        case["rows"].pop()
        with self.assertRaisesRegex(ValueError, "quarter-day"):
            column.verify(self.cases)

    def test_wrong_preceding_phase_rate_breaks_head_prediction(self):
        self.cases["default"]["rows"][12]["connections"][0]["rates_sm3_d"][1] += 1
        with self.assertRaisesRegex(ValueError, "reconstruction"):
            column.verify(self.cases)
