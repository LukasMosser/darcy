"""Synthetic failures for the local Norne verifier. No external input files needed."""

import unittest

from bench.norne.check import PLANE, compare, flow_edges, group, insert


class Comparison(unittest.TestCase):
    def test_rounding(self):
        result = compare([5, 1 + 2e-8], [5, 1], [7, 93])
        self.assertEqual(result["float32_differences"], 0)
        self.assertEqual(result["max_at_global"], 93)
        self.assertGreater(result["rmse"], 0)
        for bad in (1e-10, 1, float("inf"), float("nan")):
            with self.assertRaises(ValueError):
                compare([bad], [0], [12])
        with self.assertRaises(ValueError):
            compare([1.001], [1], [12])
        with self.assertRaises(ValueError):
            compare([1, 2], [1], [12])

    def test_vertical_jump_and_offset_contact(self):
        mask = bytearray(3 * PLANE)
        ids = [0, PLANE + 1, 2 * PLANE]
        for i in ids:
            mask[i] = 1
        grid = {"ACTNUM": mask, "NNC1": [PLANE + 2], "NNC2": [1]}
        init = {"TRANX": [0] * 3, "TRANY": [0] * 3, "TRANZ": [10, 0, 0], "TRANNNC": [1]}
        graph = flow_edges(grid, init, ids)
        self.assertEqual(graph, {(0, 2 * PLANE): 10, (0, PLANE + 1): 1})
        self.assertEqual(group((0, 2 * PLANE)), "TRANZ")
        self.assertEqual(group((0, PLANE + 1)), "TRANNNC")

    def test_duplicate_or_invalid_edge(self):
        graph = {}
        insert(graph, 8, 1, 2)
        for a, b, t in [(1, 8, 2), (3, 3, 1), (3, 4, 0), (3, 4, float("nan"))]:
            with self.assertRaises(ValueError):
                insert(graph, a, b, t)
