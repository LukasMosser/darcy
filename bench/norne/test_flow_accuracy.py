"""A loose linear tolerance can change production without changing water flow."""

import json
import unittest

from bench.norne import flow_accuracy as a


class Residuals(unittest.TestCase):
    def setUp(self):
        self.lines = [
            f"0.01 {i} 44431 {q if i == 1 else 0} 1 1"
            for q in (-2.0, 1.0)
            for i in range(7)
        ]
        self.steps = [(0.25, 0.25), (1.0, 0.75)]

    def test_signed_hto_increment_uses_seconds_and_deck_order(self):
        totals, run = a.residuals(self.lines, "1e-2", self.steps)
        self.assertEqual(totals.pop("HTO"), 21600.0)
        self.assertTrue(all(x == 0.0 for x in totals.values()))
        self.assertEqual(run, [[-2.0, 1, 0.25], [1.0, 1, 0.75]])

    def test_missing_or_misordered_batch_and_misreported_tolerance(self):
        for bad in (self.lines[:-1], list(reversed(self.lines))):
            with self.assertRaises(ValueError):
                a.residuals(bad, "1e-2", self.steps)
        with self.assertRaises(ValueError):
            a.residuals(self.lines, "1e-9", self.steps)
        with self.assertRaises(ValueError):
            a.residuals(self.lines, "1e-2", [(0.25, 0.25), (1.0, 1.0)])

    def test_nonconverged_or_corrupt_tracer_solve(self):
        for report in (
            "0.01 1 44430 0.1 2 1",
            "0.01 1 44431 nan 2 1",
            "0.01 1 44431 0.1 100 0",
        ):
            self.lines[1] = report
            with self.assertRaisesRegex(ValueError, "unexpected Flow tracer solve"):
                a.residuals(self.lines, "1e-2", self.steps)


class PairedControl(unittest.TestCase):
    def setUp(self):
        self.data = json.loads(a.OUT.read_text())

    def test_independent_mass_and_well_evidence(self):
        result = a.verify(self.data)
        self.assertEqual(result, self.data["comparison"])
        stock, tight = result["1e-2"], result["1e-9"]
        self.assertGreater(stock["flow"]["linear_defect"], 80000.0)
        self.assertLess(abs(tight["flow"]["linear_defect"]), 1.0)
        self.assertLess(abs(tight["darcy_audit"]["linear_defect"]), 1.0)
        self.assertEqual(stock["darcy_audit"]["refined_steps"], [])
        self.assertEqual(tight["darcy_audit"]["refined_steps"], [[685, 3]])
        self.assertGreater(abs(stock["relative_B2H"]), 0.01)
        self.assertGreater(abs(stock["relative_field"]["HTO"]), 0.01)
        self.assertLess(abs(tight["relative_B2H"]), 5e-5)
        self.assertLess(abs(tight["relative_field"]["HTO"]), 1e-6)
        self.assertLess(max(map(abs, tight["relative_field"].values())), 2e-4)
        for item in (stock, tight):
            self.assertGreater(item["flow"]["implied_loss"], 0.0)
            self.assertLess(
                abs(
                    item["flow"]["linear_defect"] - item["darcy_audit"]["linear_defect"]
                ),
                2.0,
            )
        for restart in result["stock_pulse_excess"].values():
            self.assertLess(restart["685"], 0.0)
            self.assertGreater(restart["725"], 0.0)

    def test_different_trajectory_or_relabelled_tolerance_is_rejected(self):
        f = self.data["1e-9"]["flow"]
        f["run"]["tolerance"] = "1e-2"
        with self.assertRaisesRegex(ValueError, "Flow inputs"):
            a.verify(self.data)
        f["reservoir_sha256"] = "changed"
        with self.assertRaisesRegex(ValueError, "stock trajectory"):
            a.verify(self.data)

    def test_bad_sign_and_failed_ledger(self):
        d = self.data["1e-2"]["darcy"]
        d["audit"]["linear_defect"] *= -1
        with self.assertRaisesRegex(ValueError, "does not close"):
            a.verify(self.data)
        d["primary_sha256"] = "changed"
        with self.assertRaisesRegex(ValueError, "primary solution"):
            a.verify(self.data)

    def test_restart_disagrees_with_measured_residual(self):
        self.data["pulse"]["2024.10"]["725"]["inventory"] += 10
        with self.assertRaisesRegex(ValueError, "stock pulse balance"):
            a.verify(self.data)

    def test_signed_rate_or_step_length_corrupted_in_archive(self):
        pulse = next(r for r in self.data["1e-2"]["flow"]["series"] if r[0] == 685)
        pulse[5] *= -1
        with self.assertRaisesRegex(ValueError, "Flow HTO integral"):
            a.verify(self.data)
        pulse[7] += 1
        with self.assertRaisesRegex(ValueError, "bad tracer residual"):
            a.verify(self.data)
