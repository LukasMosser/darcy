"""Offline checks of the stopped-well pressure decomposition."""

import json
import unittest

from bench.norne import datum


class DatumTests(unittest.TestCase):
    def setUp(self):
        self.archive = json.loads((datum.OUT / "measurements.json").read_text())

    def test_reproduce_transient_and_keep_original_bhp(self):
        result = datum.diagnose(self.archive)
        datum.check_darcy(result)
        self.assertEqual(
            result, json.loads((datum.OUT / "comparison.json").read_text())
        )
        self.assertEqual(result["top_ijk"], [11, 35, 16])
        self.assertAlmostEqual(result["column_height_m"], 132.861084, places=5)
        # Independent, full-horizon six-hour runs saw the same jump.
        previous = json.loads((datum.pressure.OUT / "shut.json").read_text())
        (trace,) = [
            t for t in previous["traces"] if t["well"] == "C-4H" and t["day"] == 421
        ]
        old = {day: (f, d) for day, f, d in trace["values"]}
        for m in result["measurements"]:
            flow, darcy = old[m["day"]]
            self.assertAlmostEqual(m["flow_bhp_bar"], flow, delta=0.002)
            self.assertAlmostEqual(m["darcy_bhp_bar"], darcy, delta=0.001)
            self.assertLess(m["max_absolute_connection_error_bar"], 0.078)
            self.assertAlmostEqual(
                m["bhp_error_bar"], m["top_error_bar"] + m["head_contribution_bar"]
            )
            self.assertAlmostEqual(
                m["darcy_with_flow_head_bar"] - m["flow_bhp_bar"], m["top_error_bar"]
            )
            for model in ("flow", "darcy"):
                self.assertLess(abs(m[model + "_net_completion_gas_sm3_d"]), 0.12)
        before, after = result["measurements"][1:3]
        self.assertAlmostEqual(before["bhp_error_bar"], 10.43685, places=4)
        self.assertAlmostEqual(before["head_contribution_bar"], 10.51115, places=4)
        self.assertAlmostEqual(before["top_error_bar"], -0.07430, places=4)
        self.assertLess(abs(after["bhp_error_bar"]), 0.011)
        change = result["change_417_25_to_417_50_bar"]
        self.assertAlmostEqual(change["flow_bhp"], 9.35834, places=4)
        self.assertAlmostEqual(change["flow_head"], -10.43673, places=4)
        self.assertAlmostEqual(change["flow_top"], -1.07839, places=4)
        self.assertAlmostEqual(change["darcy_top"], change["flow_top"], delta=0.003)
        self.assertLess(abs(change["darcy_head"]), 0.008)

    def test_replay_distinguishes_pressure_head_and_crossflow_regressions(self):
        s = self.archive["samples"][1]
        # Copying the reference BHP would imply a water-filled stagnant column.
        saved = s["darcy_bhp_bar"]
        s["darcy_bhp_bar"] = s["flow_bhp_bar"]
        with self.assertRaisesRegex(ValueError, "stagnant column"):
            datum.check_darcy(datum.diagnose(self.archive))
        s["darcy_bhp_bar"] = saved
        deep = s["connections"][-1]
        deep["darcy_bar"] += 1
        with self.assertRaisesRegex(ValueError, "completion pressure"):
            datum.check_darcy(datum.diagnose(self.archive))
        deep["darcy_bar"] -= 1
        deep["darcy_gas_sm3_d"] -= 1
        with self.assertRaisesRegex(ValueError, "crossflow imbalance"):
            datum.check_darcy(datum.diagnose(self.archive))

    def test_geometry_and_stopped_well_required(self):
        original = datum.diagnose(self.archive)
        s = self.archive["samples"][1]
        s["connections"].reverse()
        self.assertEqual(original, datum.diagnose(self.archive))
        s["datum_m"] += 1
        with self.assertRaisesRegex(ValueError, "datum"):
            datum.diagnose(self.archive)
        s["datum_m"] -= 1
        report = {
            "TIME": s["day"],
            **{k + "_C-4H": 0 for k in datum.fc.WELL[1:]},
            "WBHP_C-4H": s["darcy_bhp_bar"],
            "completions": [
                {
                    "ijk": c["ijk"],
                    "well": "C-4H",
                    "pressure_bara": c["darcy_bar"],
                    "rates": [0, 0, c["darcy_gas_sm3_d"]],
                }
                for c in reversed(s["connections"])
            ],
        }
        self.assertEqual(datum.align(s, report), s)
        with self.assertRaisesRegex(ValueError, "flowing"):
            datum.align(s, {**report, "WGIR_C-4H": 1})
        report["completions"].append(report["completions"][0])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            datum.align(s, report)
        s["connections"].pop()
        with self.assertRaisesRegex(ValueError, "completion"):
            datum.diagnose(self.archive)
        self.archive["samples"].pop()
        with self.assertRaisesRegex(ValueError, "incomplete"):
            datum.diagnose(self.archive)

    def test_restart_windows_skip_closed_connection_and_use_depth(self):
        h = [0] * 35
        h[2], h[11], h[16], h[17] = 1, 44431, 1, 3
        h[24:28] = [5, 10, 7, 1]
        h[32:35] = [6, 2, 35]
        xcon = [0] * 105
        xcon[34::35] = [0, 285, 283]
        r = {
            "seqnum": 59,
            "INTEHEAD": h,
            "DOUBHEAD": [417.25],
            "ZWEL": ["C-4H"],
            "IWEL": [0] * 4 + [3],
            "SWEL": [0] * 9 + [2543],
            "XWEL": [0] * 6 + [270],
            "ICON": [1, 11, 35, 1, 0, 0, 2, 11, 35, 19, 0, 1, 3, 11, 35, 16, 0, 1],
            "SCON": [0, 2543, 0, 2696, 0, 2676],
            "XCON": xcon,
        }
        s = datum.flow_sample(r)
        self.assertEqual(s["datum_m"], 2543)
        self.assertEqual(s["flow_bhp_bar"], 270)
        self.assertEqual([p["flow_bar"] for p in s["connections"]], [283, 285])
        with self.assertRaisesRegex(ValueError, "elapsed day"):
            datum.flow_sample({**r, "seqnum": 60})
        with self.assertRaisesRegex(ValueError, "surface rate"):
            datum.flow_sample({**r, "XWEL": [1, 0, 0, 0, 0, 0, 270]})
        with self.assertRaisesRegex(ValueError, "XCON"):
            datum.flow_sample({**r, "XCON": xcon[:-1]})
