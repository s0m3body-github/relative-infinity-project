"""Synthetic controls for presence, timing and weighting of archived responses."""
import unittest

import numpy as np

from .opto import bins, commands, effect, region, summarize


class Checks(unittest.TestCase):
    def test_clock(self):
        times = np.array([-.02, .175, .184, .185, .2, .335])
        trial = np.array([2, 0, 1, 1, 2, 0])
        grid = bins(times, trial, 175, 160, 10)
        self.assertEqual(grid.shape, (2, 16))
        self.assertEqual(grid.sum(), 4)
        self.assertEqual(grid[0].tolist(), [1, 0, 1]+[0]*13)
        self.assertEqual(grid[1].tolist(), [1, 1]+[0]*14)

    def test_normalization(self):
        x = np.array([[2, 0], [1, 0]])
        y = x[:, ::-1]
        self.assertEqual(effect(x, y, x), (1., 2.))
        self.assertEqual(effect(x, x, y), (-1., -2.))
        self.assertEqual(effect(x, x, 3*x), (0., 0.))
        self.assertEqual(effect(x, x, 0*y), (None, None))
        self.assertEqual(effect(x, y, [[1, 0], [0, 0]]), (1., None))

    def test_arms(self):
        names = ["estim_40", "opto_5", "estim-opto_biphasic_40_5_75",
                 "estim-opto_biphasic_40_5_125"]
        self.assertEqual(commands(names)[1], ["40", "5"])
        for bad in (names[1:], names[:3], ["estim_60", *names[1:]], [*names, "opto_2"]):
            self.assertIsNone(commands(bad))
        self.assertIsNone(region({"MOp1", "MD"}))
        self.assertEqual(region({"MOp1"}), "MO")
        self.assertEqual(region({"VPM", ""}), "TH")

    def test_weights(self):
        rows = [dict(animal=a, group="TH", scores={"primary": [x, y]})
                for a, x, y in (("x", 1, 1), ("x", 0, 1), ("y", 0, 0))]
        r = summarize(rows, "TH")["primary"]
        self.assertEqual(r["means"], [.25, .5, .25])
        self.assertEqual(r["positive"], [1, 1, 1])
        self.assertEqual(r["animals"], {"x": [.5, 1, .5], "y": [0, 0, 0]})
