"""Offline regressions for the Norne pressure sensitivity studies."""

import json
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.norne import pressure, shutdown


class ShutInTests(unittest.TestCase):
    def test_time_grids_retain_dates_and_other_substeps(self):
        events = [(4, 6, ["I", "J"])]
        times = [1, 1.8, 4, 4.1, 6, 9]
        self.assertEqual(
            shutdown.targets(times, events),
            [1, 1.8, 4, 4.25, 4.5, 4.75, 5, 5.25, 5.5, 5.75, 6, 9],
        )
        with self.assertRaises(ValueError):
            shutdown.targets([1, 6, 9], events)

    def test_previous_injection_and_open_completion_are_required(self):
        before = {"TIME": 1, "WWIR_W": 50, "WGIR_G": 100, "WGIR_P": 0, "WGIR_S": 25}
        after = {"TIME": 2, "STOP_W": 1, "STOP_G": 1, "STOP_P": 1, "WBHP_S": 0}
        self.assertEqual(
            list(shutdown.stops([before, after], [before, after])), [(1, 2, ["G", "W"])]
        )
        after["TIME"] = 10
        self.assertEqual(list(shutdown.stops([before, after], [before, after])), [])

    def test_flow_time_grid_rejects_missing_or_reordered_steps(self):
        rows = [{"TIME": t} for t in range(1, 351)] + [{"TIME": 3312}]
        self.assertEqual(len(pressure.endpoints(rows).split()), 351)
        with self.assertRaises(ValueError):
            pressure.endpoints(rows[:-1])
        rows[2] = rows[1]
        with self.assertRaises(ValueError):
            pressure.endpoints(rows)

    def test_pressure_limits_and_stagnant_columns(self):
        metrics = pressure.compare()
        self.assertEqual(metrics["cpu_replay"]["both_zero_rate"]["count"], 575)
        self.assertLess(metrics["cpu_replay"]["both_zero_rate"]["rmse_bar"], 1.0)
        self.assertEqual(metrics["cpu_replay"]["only_one_zero_rate"]["count"], 1)
        self.assertEqual({s["day"] for s in metrics["winter"]}, {345, 421})
        for event in metrics["winter"]:
            self.assertLess(
                abs(event["quarter_day_flow"] - event["darcy-adaptive"]), 0.6
            )
            self.assertLess(abs(event["flow"] - event["cpu_replay"]), 0.01)
        for event in metrics["events"]:
            self.assertAlmostEqual(
                event["daily_flow"], event["darcy-adaptive"], places=5
            )
            self.assertAlmostEqual(event["gpu_flow"], event["darcy-fast"], places=5)
            self.assertGreater(abs(event["daily_flow"] - event["flow"]), 50)

    def test_malformed_targets_fail(self):
        with self.assertRaises(ValueError):
            shutdown.indexed([{"TIME": 1}, {"TIME": 1}, {"TIME": 3312}])
        with self.assertRaises(ValueError):
            shutdown.indexed([{"TIME": 1}, {"TIME": 9}])
        replay = json.loads((pressure.OUT / "replay.json").read_text())
        self.assertNotIn("completions", replay["metadata"])
        self.assertEqual(len(replay["reports"]), 247)
