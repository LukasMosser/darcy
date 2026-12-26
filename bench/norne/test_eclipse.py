"""Offline failure checks for actual Flow ↔ Darcy UNRST continuations."""

import json
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.norne import eclipse, eclipse_switch


class EclipseExchange(unittest.TestCase):
    def setUp(self):
        self.record = json.loads((eclipse.OUT / "handoffs.json").read_text())

    def test_real_restart_directions_and_cumulative_fields(self):
        values = eclipse.compare(self.record)
        for direction in ("flow_darcy", "darcy_flow"):
            early = values[f"8_{direction}"]
            self.assertLess(early["max_bhp_bar"], 0.001)
            self.assertLess(early["max_field_bar"], 0.001)
            self.assertLess(abs(early["final_delta"]["FOPT"]), 0.01)
            late = values[f"502_{direction}"]
            self.assertLess(late["max_field_bar"], 0.001)
            self.assertLess(abs(late["tracer_increments_delta"]["FTPTSEA"]), 0.004)
        self.assertLess(values["502_darcy_flow"]["max_bhp_bar"], 0.4)
        late = values["502_flow_darcy"]
        self.assertLess(abs(late["tracer_increments_delta"]["FTPTSEA"]), 1e-6)
        self.assertLess(abs(late["final_delta"]["FOPT"]), 0.03)
        self.assertLess(self.record["cases"]["502"]["max_balance_error"], 1e-12)
        self.assertLess(self.record["cases"]["502"]["opening_balance"], -1)

    def test_gas_to_water_conversion_exposes_discrepancy(self):
        # Keep the original comparison against Flow's default tolerances.
        late = self.record["cases"]["502"]
        a, b = late["flow_flow"]["rows"], late["flow_darcy"]["rows"]
        errors = {
            (k, i["TIME"]): abs(i[k] - j[k])
            for i, j in zip(a, b, strict=True)
            for k in i
            if k.startswith("WBHP_")
        }
        self.assertEqual(max(errors, key=errors.get), ("WBHP_C-1H", 504))
        self.assertAlmostEqual(max(errors.values()), 5.36617, places=4)
        self.assertLess(
            max(v for (name, _), v in errors.items() if name != "WBHP_C-1H"), 0.001
        )

    def test_tighter_flow_tolerances_resolve_the_switch_transient(self):
        record = json.loads((eclipse.OUT / "switch.json").read_text())
        errors = eclipse_switch.compare(record, self.record["cases"]["502"])
        self.assertEqual(errors, record["errors"])
        self.assertGreater(max(r["max_water_sm3_d"] for r in errors["default"]), 238.0)
        self.assertGreater(errors["default"][1]["bhp_bar"], 5.36)
        for row, (bhp, perf, rate) in zip(
            errors["tight"],
            [(0.079, 0.104, 2.2), (0.010, 0.010, 0.98), (0.003, 0.003, 0.17)],
            strict=True,
        ):
            self.assertLess(row["bhp_bar"], bhp)
            self.assertLess(row["max_connection_bar"], perf)
            self.assertLess(row["max_water_sm3_d"], rate)

    def test_switch_must_keep_restart_completion_and_solver_settings(self):
        for key in ("tolerance", "input", "cell", "rate", "day", "pressure"):
            record = json.loads((eclipse.OUT / "switch.json").read_text())
            run = record["tight"]["run"]
            row = record["tight"]["rows"][0]
            if key == "tolerance":
                run["command"].pop()
            elif key == "input":
                run["input_sha256"]["SAVED.UNRST"] = "different"
            elif key == "cell":
                row["connections"][0][2] = 20
            elif key == "rate":
                row["connections"][0][4] *= -1
            elif key == "day":
                row["day"] = 504
            else:
                record["default"]["rows"][0]["bhp_bar"] += 0.001
            with self.subTest(key=key), self.assertRaises(ValueError):
                eclipse_switch.compare(record, self.record["cases"]["502"])

    def test_reset_well_ledger_or_reset_darcy_field_total_fails(self):
        record = self.record["cases"]["502"]
        record["flow_flow"]["well_sums"][0]["FTPTSEA"] = 0.0
        with self.assertRaisesRegex(ValueError, "well tracer"):
            eclipse.compare(self.record)
        self.setUp()
        self.record["cases"]["502"]["flow_darcy"]["rows"][0]["FTITSEA"] = 0.0
        with self.assertRaisesRegex(ValueError, "tracer rate"):
            eclipse.compare(self.record)

    def test_wrong_file_and_missing_substep_fail(self):
        early = self.record["cases"]["8"]
        early["darcy_flow"]["run"]["input_sha256"]["SAVED.UNRST"] = early[
            "flow_unrst_sha256"
        ]
        with self.assertRaisesRegex(ValueError, "mismatched Flow"):
            eclipse.compare(self.record)
        self.setUp()
        self.record["cases"]["8"]["flow_darcy"]["rows"].pop(1)
        with self.assertRaisesRegex(ValueError, "continuation reports"):
            eclipse.compare(self.record)
