"""Regression checks for the day-502 controls, cutbacks and GPU evidence."""

import copy
import unittest

from bench.norne import check_winter as winter


class PrescribedSteps(unittest.TestCase):
    def test_nested_halvings_and_retry_from_accepted_state(self):
        self.assertEqual(winter.replay_cuts([2, 10], [2, 10]), 0)
        # Two rejected attempts to reach 10 from 2, then one more from 4.
        self.assertEqual(winter.replay_cuts([2, 4, 7, 10], [2, 10]), 3)
        for times in (
            [2, 5, 10],
            [2, 6],
            [2, 2, 10],
            [3, 10],
            [2, 10, 11],
            [2, 10 - 1e-11, 10],
        ):
            with self.subTest(times=times), self.assertRaises(ValueError):
                winter.replay_cuts(times, [2, 10])

    def test_rejected_attempt_does_not_transport_sea(self):
        run = winter.reopen.read("h100")["gpu"]["validation"]
        # One exhausted Newton loop ends with an assembly, one failed
        # linear solve skips its update. Neither advances transport.
        run["rejected"] += 2
        run["assemblies"] += 2
        run["gpu_assemblies"] += 2
        run["newton"] += 1
        winter.counters(run, "gpu")
        for key in ("gpu_updates", "gpu_tracer_steps", "gpu_assemblies", "rejected"):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "counters"):
                winter.counters({**run, key: run[key] + 1}, "gpu")


class Winter(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.flow = winter.read("flow")
        cls.h100 = winter.read("h100")
        cls.gpu = cls.h100["gpu"]["validation"]

    def test_recompletion_phase_changes_and_zero_rate(self):
        winter.validate(self.gpu, "gpu", self.flow)
        for day, well in ((345, "C-1H"), (421, "C-4H")):
            rows = copy.deepcopy(self.gpu["reports"])
            key = "WBHP_" + well
            ref = self.flow["reports"][winter.DAYS.index(day)]
            next(r for r in rows if r["TIME"] == day)[key] = ref[key] + 0.1
            with (
                self.subTest(day=day, key=key),
                self.assertRaisesRegex(ValueError, "Zero-rate"),
            ):
                winter.matched_through(rows, self.flow)
        for day, key, value in (
            (421, "SHUT_C-4H", True),
            (424, "WGIR_C-4H", 0),
            (439, "WTIRSEA_C-1H", 0),
            (441, "WWIR_C-2H", 1),
            (452, "WWIR_C-2H", 0),
            (475, "WTIRSEA_C-2H", 0),
            (480, "WOPR_D-2H", 1),
            (480, "WGIR_C-4H", 1),
            (484, "WOPR_D-2H", 0),
            (484, "WTIRSEA_C-4H", 0),
            (502, "WGIR_C-4H", 0),
            (502, "sea_in_place", 0),
            (502, "FTPCSEA", 0),
            (502, "WTPCSEA_D-4H", 0.5),
            (502, "WOPR_B-2H", 1),
        ):
            run = copy.deepcopy(self.gpu)
            next(r for r in run["reports"] if r["TIME"] == day)[key] = value
            with self.subTest(day=day, key=key), self.assertRaises(ValueError):
                winter.validate(run, "gpu", self.flow)
        run = copy.deepcopy(self.gpu)
        next(p for p in run["completions"] if p["well"] == "C-2H")["ijk"] = [24, 14, 18]
        with self.assertRaisesRegex(ValueError, "completions"):
            winter.validate(run, "gpu", self.flow)

    def test_timestep_and_inventory_accounting(self):
        with self.assertRaisesRegex(ValueError, "rollback"):
            winter.validate(
                {**self.gpu, "rejected": self.gpu["rejected"] + 1}, "gpu", self.flow
            )
        previous = self.h100["previous"]["validation"]
        with self.assertRaisesRegex(ValueError, "timestep cap"):
            winter.validate(previous, "adaptive", self.flow)
        for key in ("FGIT", "FWIT", "FWPT", "FTPTSEA", "FTITSEA"):
            rows = copy.deepcopy(self.gpu["reports"])
            next(r for r in rows if not r["report"] and r["TIME"] > 360)[key] += 10
            with (
                self.subTest(key=key),
                self.assertRaisesRegex(ValueError, "integrated"),
            ):
                winter.transport(rows)

    def test_reference_trajectory_and_gross_injection(self):
        fine = winter.read("refined_flow-4")
        winter.refined_flow(fine, self.flow)
        times = [441.125 if t == 441.25 else t for t in fine["endpoints"]]
        with self.assertRaisesRegex(ValueError, "trajectory"):
            winter.refined_flow({**fine, "endpoints": times}, self.flow)
        bad = copy.deepcopy(fine)
        bad["reports"][winter.DAYS.index(345)]["FWIR"] = 1
        with self.assertRaisesRegex(ValueError, "refined FWIR"):
            winter.refined_flow(bad, self.flow)
        bad = copy.deepcopy(self.flow)
        bad["water_accounting"]["integrated_ftirsea_sm3"] += 1
        with self.assertRaisesRegex(ValueError, "FTIRSEA"):
            winter.accounting(bad)

    def test_cuda_proof_and_timers(self):
        winter.verify_device(self.h100["verification"], self.gpu, self.flow)
        with self.assertRaisesRegex(ValueError, "verification"):
            winter.verify_device(self.gpu, self.gpu, self.flow)
        gpu = winter.read("flow_gpu")
        julia = winter.read("jutul_gpu_flat")
        winter.references(self.flow, gpu, julia)
        for data, key, value in (
            (gpu["trials"][0], "gpu_log", []),
            (gpu["medians"], "wall_s", 0),
            (julia["proof"], "linear_residual_type", "Array"),
            (julia, "comparable", True),
            (julia["trials"][1], "total_s", 0),
        ):
            old = data[key]
            data[key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                winter.references(self.flow, gpu, julia)
            data[key] = old

    def test_coarse_cell_history(self):
        group = copy.deepcopy(self.h100["gpu"])
        winter.cells(group, "gpu", False)
        group["cell_errors"]["480"]["sea"]["rmse"] = 0.1
        with self.assertRaisesRegex(ValueError, "sea on day 480"):
            winter.cells(group, "gpu", False)

    def test_cell_summary_invariants(self):
        cells = self.h100["gpu"]["cell_errors"]["502"]
        counts = winter.cell_summary(cells, "gpu")
        self.assertEqual(
            counts,
            winter.cell_summary(
                self.h100["adaptive"]["cell_errors"]["502"], "adaptive"
            ),
        )
        for name, key, value in (
            ("pressure", "rmse", 0),
            ("sea", "mae", -1e-10),
            ("sea", "max_abs", float("inf")),
            ("sw", "max_abs", 0),
            ("sg", "worst_global", 46 * 112 * 22),
            ("rs", "mae", float("nan")),
            ("rv", "rmse", -0.01),
            ("rs_oil", "count", 0),
            ("rv_gas", "count", 44432),
        ):
            modified = copy.deepcopy(cells)
            modified[name][key] = value
            with (
                self.subTest(name=name, key=key),
                self.assertRaisesRegex(ValueError, "statistics"),
            ):
                winter.cell_summary(modified, "gpu")
