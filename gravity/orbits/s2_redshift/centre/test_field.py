import unittest
import numpy as np
from . import field as f


class Field(unittest.TestCase):
    def test_flux_and_stationarity(self):
        for law in f.d.LAWS:
            r = np.linspace(2, 34, 513)
            np.testing.assert_allclose(f.flux(r, 1 / r), -1, atol=2e-13, rtol=0)
            p = f.wave(law, "optical", 512, 1.0, 0.0)
            self.assertEqual(p["energy"], 0.0)
            self.assertEqual(np.abs(p["traces"]).max(), 0.0)

    def test_flat_wave(self):
        v = f.wave("exp", "uniform", 1024, 1.0, 1e-4)
        np.testing.assert_allclose(v["peak_times"], [1, 4, 7], atol=0.06, rtol=0)
        self.assertLess(v["defect"], 0.01)
        self.assertLess(v["early"], 0.01)

    def test_controls(self):
        a = f.controls("exp")
        self.assertEqual(len(a["ranges"]), 220)
        self.assertEqual([x["inside"] for x in a["shadow"]], [False, True])
        self.assertEqual(
            [x["inside"] for x in f.controls("gr")["shadow"]], [True, True]
        )
        self.assertIsNone(f.controls("flat")["ranges"])

    def test_missing(self):
        with self.assertRaises(ValueError):
            f.panel("gr", "uniform", [])
        with self.assertRaises(ValueError):
            f.combine([])
