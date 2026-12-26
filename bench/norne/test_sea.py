"""Detect silent loss of water and tracer physics in the Norne archive."""

import copy
import unittest

from bench.norne.check_sea import cells, read, refinement, validate


class Seawater(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.flow = read("flow")
        cls.h100 = read("h100")

    def test_controls_and_mass(self):
        gpu = self.h100["gpu"]["validation"]
        validate(gpu, "gpu", self.flow)
        for day, key, change in (
            (268, "FTIRSEA", 0),
            (297, "sea_in_place", 0),
            (299, "WOPR_E-3H", 1),
            (316, "WGIR_C-1H", 100),
            (329, "FWIR", 1),
            (341, "WGIR_C-1H", 0),
            (341, "WGIR_C-1H", 5000),
            (341, "FTPTSEA", 0),
        ):
            modified = copy.deepcopy(gpu)
            next(row for row in modified["reports"] if row["TIME"] == day)[key] = change
            with self.subTest(key=key), self.assertRaises(ValueError):
                validate(modified, "gpu", self.flow)

    def test_convergence_sensitivity(self):
        gpu = read("strict/h100")["gpu"]
        cells(gpu, "gpu", False, strict=True)
        # A spike in the tight comparison must fail even on the switch date.
        gpu["cell_errors"]["329"] = self.h100["gpu"]["cell_errors"]["329"]
        with self.assertRaisesRegex(ValueError, "pressure on day 329"):
            cells(gpu, "gpu", False, strict=True)

    def test_execution(self):
        gpu = self.h100["gpu"]["validation"]
        for counter in ("gpu_tracer_steps", "gpu_well_solves", "gpu_damping_updates"):
            with (
                self.subTest(counter=counter),
                self.assertRaisesRegex(ValueError, "counters"),
            ):
                validate({**gpu, counter: 0}, "gpu", self.flow)
        modified = copy.deepcopy(self.h100)
        modified["refinement"]["10"]["endpoints"][0] = 0.75
        with self.assertRaisesRegex(ValueError, "trajectory"):
            refinement(modified)
