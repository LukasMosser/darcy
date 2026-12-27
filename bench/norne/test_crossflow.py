"""Pressure pivots, tracer returns and Flow timestep bookkeeping."""

import ast
import copy
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from bench.norne import crossflow as c


class Crossflow(unittest.TestCase):
    def test_a_cut_is_an_attempt_but_not_an_accepted_summary(self):
        log = "Starting time step 0\nTimestep chopped to 0.990000 days\nStarting time step 0\n"
        self.assertEqual(c.flow_work(log, 2, 1), {"accepted": 1, "rejected": 1})
        for attempts, count in [(2, 2), (1, 1), (2, 0)]:
            with self.assertRaises(ValueError):
                c.flow_work(log, attempts, count)

    def test_return_accounting_and_every_step_integral(self):
        rows = []
        for day in (0.25, 0.5):
            row = {"TIME": day}
            for name in c.fc.TRACERS:
                t = "sea" if name == "SEA" else name
                for prefix, value in (
                    ("FTIR", 4),
                    ("FTIT", 4 * day),
                    ("FTPR", 1),
                    ("FTPT", day),
                    ("FTPC", 0.5),
                ):
                    row[prefix + name] = value
                row.update(
                    {
                        t + "_crossflow_loss": day,
                        t + "_in_place": 2 * day,
                        t + "_opening_balance": 0,
                        t + "_balance_error": 0,
                    }
                )
            rows.append(row)
        self.assertEqual(c.check_tracer(rows), dict.fromkeys(c.fc.TRACERS, 0.0))
        for name, value in (
            ("FTPR2FB", 2.0),
            ("FTIRTFB", 3.0),
            ("HTO_crossflow_loss", 0.0),
            ("sea_opening_balance", 1.0),
            ("4FB_in_place", 0.0),
            ("FTPTDFB", 0.0),
        ):
            changed = copy.deepcopy(rows)
            changed[-1][name] = value
            with self.subTest(name=name), self.assertRaises(ValueError):
                c.check_tracer(changed)

    def test_transient_coverage_cannot_shrink_or_move(self):
        ref = c.load(c.OUT / "flow-events.json")[0]["transients"]
        self.assertEqual(c.transient_metrics(ref, ref)["count"], 496)
        for points in [
            ref[:-1],
            ref[:-1] + ref[:1],
            ref[:-1] + [["wrong", 1, 300]],
            ref[:-1] + [[*ref[-1][:2], float("nan")]],
        ]:
            with self.assertRaises(ValueError):
                c.transient_metrics(points, ref)

    def test_full_gpu_replay_survives_indefinite_pressure_trial(self):
        base = c.load(c.fc.OUTPUT / "flow.json")[1]
        for platform in ("cpu", "gpu"):
            m, rows = c.load(c.OUT / f"{platform}-replay.json")
            self.assertEqual(
                m["command"][-3:], ["--endpoints", "steps.txt", "--flow-tracers"]
            )
            self.assertGreater(m["rejected"], 0)
            self.assertEqual(m["gpu_updates"] > 0, platform == "gpu")
            self.assertEqual(rows[-1]["TIME"], 3312.0)
            pair = c.comparison(rows, base)
            self.assertEqual(pair["bhp"]["both_zero_rate"]["count"], 575)
            self.assertLess(pair["bhp"]["both_zero_rate"]["rmse_bar"], 0.6)
            for name in c.fc.TRACERS:
                self.assertLess(abs(pair["relative_final"]["FTPT" + name]), 0.0061)
                self.assertLess(m["max_tracer_imbalance"][name], 1e-9)

    def test_stagnant_column_and_event_step_ablation(self):
        ref = [[e["well"], t, v] for e in c.stops() for t, v, _ in e["values"]]

        def error(label):
            return c.short(c.load(c.OUT / (label + ".json"))[1], ref)["rmse_bar"]

        self.assertGreater(error("cpu-before-shutdown"), 1.6)
        self.assertLess(error("cpu-shutdown"), 1.25)
        self.assertLess(error("gpu-shutdown"), 1.25)
        self.assertGreater(error("gpu-fast"), 5.0)
        self.assertLess(error("gpu-event"), 1.4)

    def test_independent_rates_and_refinement_sensitivity(self):
        meta, ref = c.load(c.OUT / "flow-events.json")
        self.assertEqual((meta["accepted"], meta["rejected"]), (1504, 1))
        self.assertEqual(meta["step_max_days"], 3.0)
        original = c.load(c.fc.OUTPUT / "flow.json")[1]
        data, rows = c.load(c.OUT / "gpu-event.json")
        self.assertNotIn("--endpoints", data["command"])
        self.assertIn("--event-steps", data["command"])
        self.assertEqual(data["step_max_days"], 3)
        metrics = c.comparison(rows, ref)
        self.assertLess(metrics["bhp"]["both_zero_rate"]["rmse_bar"], 0.7)
        for n in c.fc.TRACERS:
            self.assertLess(abs(metrics["relative_final"]["FTPT" + n]), 0.013)
        # Preserve the large difference from coarse Flow as well.
        self.assertLess(
            c.comparison(rows, original)["relative_final"]["FTPT4FB"], -0.12
        )

    def test_refined_replay_keeps_the_hto_failure_visible(self):
        base, flow = c.load(c.OUT / "flow-events.json")
        data, rows = c.load(c.OUT / "cpu-refined.json")
        errors = c.outside_tracer_screen(c.comparison(rows, flow), "refined")
        self.assertEqual(errors.keys(), {"HTO"})
        self.assertAlmostEqual(errors["HTO"], -0.012673, places=5)
        delta = (
            data["HTO_well_production"]["B-2H"] - base["HTO_well_production"]["B-2H"]
        )
        self.assertAlmostEqual(delta, -1881.51, places=1)
        points = [{"TIME": 0.25, "WTPRHTO_B-2H": 1.0, "FTPTHTO": 0.25}]
        self.assertEqual(c.well_production(points, "HTO"), {"B-2H": 0.25})
        points[0]["WTPRHTO_B-2H"] = 0.0
        with self.assertRaises(ValueError):
            c.well_production(points, "HTO")

    def test_track_workover_and_actual_producer_integral(self):
        base, flow = c.load(c.OUT / "flow-events.json")
        meta, rows = c.load(c.OUT / "cpu-track-refined.json")
        self.assertAlmostEqual(meta["pulse"]["WOPR_B-1H"], 3857.82421875, delta=1)
        self.assertAlmostEqual(meta["pulse"]["FTITHTO"], 6898000, delta=1e-6)
        pair = c.comparison(rows, flow)
        self.assertLess(pair["bhp"]["both_zero_rate"]["rmse_bar"], 0.5)
        self.assertEqual(set(c.outside_tracer_screen(pair, "refined")), {"HTO"})
        parts = c.attribute(meta["HTO_B2H"], base["HTO_B2H"])
        self.assertAlmostEqual(parts["net"], -1641.0794, places=3)
        self.assertAlmostEqual(
            parts["net"],
            meta["HTO_well_production"]["B-2H"] - base["HTO_well_production"]["B-2H"],
            places=5,
        )
        self.assertLess(abs(parts["net"]), 1700)
        with self.assertRaises(ValueError):
            c.pulse([{"TIME": 685, **meta["pulse"], "FTITHTO": 0}])

    def test_hto_attribution_retains_retries_and_balances_products(self):
        data = c.load(c.OUT / "cpu-refined.json")[0]["HTO_B2H"]
        ref = c.load(c.OUT / "flow-events.json")[0]["HTO_B2H"]
        parts = c.attribute(data, ref)
        self.assertAlmostEqual(parts["water_rate"], 117.4953, places=3)
        self.assertAlmostEqual(parts["concentration"], -1999.0014, places=3)
        self.assertAlmostEqual(parts["net"], -1881.5064, places=3)
        with self.assertRaises(ValueError):
            c.attribute(data[1:], ref)
        with self.assertRaises(ValueError):
            c.attribute([[1, 2, 0.5, 1.1]], [[1, 2, 0.5, 1]])

    def test_cuda_stream_has_a_single_bounded_worker(self):
        # Modal 1.6.4 rejects even retries=0 on generator functions at import.
        module = ast.parse(Path(c.__file__).with_name("crossflow_gpu.py").read_text())
        worker = next(f for f in module.body if getattr(f, "name", None) == "benchmark")
        self.assertTrue(any(isinstance(n, ast.Yield) for n in ast.walk(worker)))
        args = {k.arg: k.value for k in worker.decorator_list[0].keywords}
        self.assertNotIn("retries", args)
        self.assertEqual(ast.literal_eval(args["max_containers"]), 1)
        self.assertLessEqual(ast.literal_eval(args["timeout"]), 130)


if __name__ == "__main__":
    unittest.main()
