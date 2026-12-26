"""Regression checks for shut-in crossflow and SEA timestep sensitivity."""

import copy
import unittest

from bench.norne.check_reopen import (
    cells,
    crossflow,
    read,
    refined_flow,
    refinement,
    validate,
)


class Reopen(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.flow = read("flow")
        cls.fine = read("refined_flow")
        cls.h100 = read("h100")

    def test_disconnect_and_recomplete(self):
        gpu = self.h100["gpu"]["validation"]
        validate(gpu, "gpu", self.flow)
        for day, key, value in (
            (345, "SHUT_C-4H", False),
            (345, "WBHP_C-1H", 0),
            (345, "WGIR_C-4H", 1),
            (345, "WWPR_B-2H", 1),
            (345, "FTIRSEA", self.flow["reports"][-2]["FTIRSEA"]),
            (352.5, "WGIR_C-1H", 0),
            (360, "WGIR_C-4H", 0),
            (360, "WOPR_E-3H", 0),
            (360, "sea_in_place", 0),
        ):
            modified = copy.deepcopy(gpu)
            next(r for r in modified["reports"] if r["TIME"] == day)[key] = value
            with self.subTest(day=day, key=key), self.assertRaises(ValueError):
                validate(modified, "gpu", self.flow)
        modified = copy.deepcopy(gpu)
        c4 = next(p for p in modified["completions"] if p["well"] == "C-4H")
        c4["ijk"] = [11, 35, 1]
        with self.assertRaisesRegex(ValueError, "completions"):
            validate(modified, "gpu", self.flow)

    def test_flow_gross_return_is_distinct_from_surface_rate(self):
        crossflow(self.flow, False)
        modified = copy.deepcopy(self.flow)
        modified["shutdown_c1h"]["connections"][0]["water_sm3_d"] = 0
        with self.assertRaisesRegex(ValueError, "net C-1H"):
            crossflow(modified, False)
        modified = copy.deepcopy(self.flow)
        modified["reports"][-2]["FTIRSEA"] = 0
        with self.assertRaisesRegex(ValueError, "gross return"):
            crossflow(modified, False)

    def test_device_work_and_cell_errors(self):
        group = self.h100["gpu"]
        gpu = group["validation"]
        for key in (
            "gpu_assemblies",
            "gpu_updates",
            "gpu_damping_updates",
            "gpu_well_solves",
            "gpu_tracer_steps",
        ):
            with (
                self.subTest(counter=key),
                self.assertRaisesRegex(ValueError, "counters"),
            ):
                validate({**gpu, key: 0}, "gpu", self.flow)
        modified = copy.deepcopy(group)
        modified["cell_errors"]["345"]["sea"]["rmse"] = 0.01
        with self.assertRaisesRegex(ValueError, "sea on day 345"):
            cells(modified, "gpu", False)

    def test_controller_and_refined_reference(self):
        validate(self.h100["adaptive"]["validation"], "adaptive", self.flow)
        refinement(self.h100, self.fine)
        newton = self.h100["newton"]["validation"]
        with self.assertRaisesRegex(ValueError, "timestep cap"):
            validate(newton, "adaptive", self.flow)
        with self.assertRaisesRegex(ValueError, "No improvement"):
            refinement({**self.h100, "adaptive": self.h100["newton"]}, self.fine)
        with self.assertRaisesRegex(ValueError, "trajectory"):
            refined_flow({**self.fine, "endpoints": self.fine["endpoints"][:-1]}, 0.5)
        with self.assertRaisesRegex(ValueError, "trajectory"):
            refined_flow(read("refined_flow-4"), 0.5)
        modified = copy.deepcopy(self.h100)
        modified["refinement"]["0.5"]["endpoints"][0] = 0.75
        with self.assertRaisesRegex(ValueError, "trajectory"):
            refinement(modified, self.fine)
