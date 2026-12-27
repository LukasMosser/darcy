"""Retain the conservative HTO history independently of the audit trajectory."""

import json
import unittest

from bench.norne import tracer_audit as audit


class Audit(unittest.TestCase):
    def setUp(self):
        self.data = json.loads(audit.OUT.read_text())

    def test_mass_excess_is_not_hidden_in_the_conservative_solution(self):
        result = audit.verify(self.data)
        self.assertEqual(result, self.data["comparison"])
        self.assertAlmostEqual(
            result["flow_excess_excluding_losses"], 77352.39, places=2
        )
        self.assertLess(abs(result["darcy"]["excess"]), 0.007)
        self.assertGreater(abs(result["darcy"]["relative_produced"]), 0.01)

    def test_flow_linear_update_reproduces_b2h_and_the_inventory_excess(self):
        result = audit.verify(self.data)
        rates = result["audit"]
        self.assertLess(abs(rates["B2H_difference"]["net"]), 5.0)
        self.assertLess(abs(rates["relative_produced"]), 1e-6)
        self.assertLess(abs(rates["relative_B2H"]), 5e-5)
        self.assertAlmostEqual(
            self.data["audit"]["inventory"], self.data["flow"]["inventory"], delta=2.0
        )
        self.assertEqual(self.data["audit"]["clipped"], 0.0)
        self.assertGreater(rates["excess"], 80000)
        self.assertEqual(self.data["run"]["accepted"], 1506)
        for key in ("FOPT", "FWPT", "FGPT"):
            self.assertLess(abs(self.data["run"]["relative_final"][key]), 1e-5)

    def test_missing_target_and_nonconverged_solve(self):
        self.data["series"][0][5] = 0.011
        with self.assertRaisesRegex(ValueError, "residual"):
            audit.verify(self.data)
        self.data["series"].pop()
        with self.assertRaisesRegex(ValueError, "missing accepted time"):
            audit.verify(self.data)

    def test_bad_well_rate_or_cumulative(self):
        self.data["series"][-1][4] = self.data["series"][-1][3] + 1
        with self.assertRaisesRegex(ValueError, "invalid rate"):
            audit.verify(self.data)
        self.data["series"][-1][4] = 0
        self.data["audit"]["produced"] += 5
        with self.assertRaisesRegex(ValueError, "tracer integral"):
            audit.verify(self.data)

    def test_invalid_conservative_inventory(self):
        self.data["darcy"]["inventory"] -= 1
        with self.assertRaisesRegex(ValueError, "conservative mass"):
            audit.verify(self.data)
