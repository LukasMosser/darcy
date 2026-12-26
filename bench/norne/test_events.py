"""Regression checks for the archived Norne workovers and CUDA runs."""

import copy
import unittest
from unittest.mock import patch

from bench.norne.check_events import check_julia, events, read, validate


class Events(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.flow = read("flow")
        cls.gpu = read("h100")["gpu"]["validation"]

    def test_open_connections_and_device_updates(self):
        validate(self.gpu, "gpu", self.flow)
        for key in ("gpu_updates", "gpu_assemblies", "cycles"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                validate({**self.gpu, key: 0}, "gpu", self.flow)
        changed = copy.deepcopy(self.gpu)
        changed["completions"][0]["ijk"] = [0, 0, 0]
        with self.assertRaisesRegex(ValueError, "completions"):
            validate(changed, "gpu", self.flow)
        changed = copy.deepcopy(self.gpu)
        changed["reports"][-1]["WOPR_D-4H"] *= 0.5
        with self.assertRaisesRegex(ValueError, "reopened oil rate"):
            validate(changed, "gpu", self.flow)

    def test_shut_and_reopened_rates(self):
        for day, key, value in (
            (144, "WOPR_B-4H", 1),
            (168, "SHUT_B-4H", False),
            (176, "WOPR_B-4H", 0),
            (207, "WGPR_D-4H", 1),
            (229, "WOPR_D-4H", 0),
            (252, "WWPR_C-1H", 1),
            (230, "WWIR_C-1H", 1),
        ):
            rows = [row.copy() for row in self.gpu["reports"] if row["report"]]
            next(r for r in rows if r["TIME"] == day)[key] = value
            with self.subTest(day=day), self.assertRaises(ValueError):
                events(rows, darcy=True)

    def test_partial_gpu_sample_requires_device_execution(self):
        sample = read("jutul_gpu_flat")
        sample["proof"]["reservoir_execution"] = "Host"
        hashes = read("flow_gpu")["input_sha256"]
        with (
            patch(
                "bench.norne.check_events.read",
                side_effect=lambda k: sample if k == "jutul_gpu_flat" else read(k),
            ),
            self.assertRaisesRegex(ValueError, "device execution"),
        ):
            check_julia(hashes)
