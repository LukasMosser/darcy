"""Regression tests for the independent Norne reference comparison."""

import copy
import unittest

from bench.norne import compare_winter as comparison


class Comparison(unittest.TestCase):
    def test_zero_and_dilute_production(self):
        ref = comparison.read("flow")["reports"]
        result = comparison.measure(ref, ref)
        points = result["produced_sea"]
        self.assertEqual(len(points), 40)
        self.assertNotIn("relative", points[0])
        self.assertEqual(points[-1]["relative"], 0)
        self.assertEqual(result["peak_normalized_rmse"]["FTPRSEA"], 0)
        bad = copy.deepcopy(ref)
        bad[5]["TIME"] += 0.5
        with self.assertRaisesRegex(ValueError, "dates"):
            comparison.measure(bad, ref)
        bad[5] = {**ref[5], "FTPTSEA": float("nan")}
        with self.assertRaisesRegex(ValueError, "Nonfinite"):
            comparison.measure(bad, ref)

    def test_interpolated_breakthrough_and_plateau(self):
        data = [(0, 0.0), (1, 2e-6), (3, 2e-6), (4, 1.0), (5, 1.0)]
        times = comparison.crossings(data)
        self.assertEqual(times["1"], 0.5)
        self.assertEqual(times["1000000"], 4.0)
        self.assertTrue(3 < times["100"] < times["10000"] < 4)
        with self.assertRaisesRegex(ValueError, "Missing SEA crossing"):
            comparison.crossings(data[:3])

    def test_inconsistent_substep_totals(self):
        data = comparison.read("flow")
        steps = data["substeps"]
        times = [r["TIME"] for r in steps]
        totals = [r["FTPTSEA"] for r in steps]
        comparison.curve(times, totals, data["reports"])
        totals[-1] *= 2
        with self.assertRaisesRegex(ValueError, "disagree"):
            comparison.curve(times, totals, data["reports"])
        totals[-1] = 0
        with self.assertRaisesRegex(ValueError, "Invalid cumulative"):
            comparison.curve(times, totals, data["reports"])

    def test_no_tracer_credit_without_exported_fields(self):
        julia = comparison.read("jutul_gpu_flat")["reports"]
        ref = comparison.read("flow")["reports"]
        data = comparison.measure(julia, ref, tracer=False)
        self.assertNotIn("FTPTSEA", data["relative_final"])
        self.assertNotIn("produced_sea", data)
        self.assertIn("FWPT", data["relative_final"])

    def test_intermediate_breakthrough_is_checked(self):
        data = comparison.read("comparison")
        comparison.accuracy(data)
        points = data["adaptive"]["produced_sea"]
        for day, delta in [(252, 1e-6), (360, 1e-5), (484, 0.05)]:
            row = next(r for r in points if r["day"] == day)
            saved = row["difference_sm3"]
            row["difference_sm3"] = delta
            with (
                self.subTest(day=day),
                self.assertRaisesRegex(ValueError, "cumulative SEA"),
            ):
                comparison.accuracy(data)
            row["difference_sm3"] = saved

    def test_audit_cannot_skip_steps(self):
        gpu = comparison.read("h100")
        audit = comparison.read("sensitivity")
        flow = comparison.read("flow")
        comparison.sensitivity(gpu, audit, flow)
        audit["verify_adaptive"]["times"].pop(-2)
        with self.assertRaises(ValueError):
            comparison.sensitivity(gpu, audit, flow)
