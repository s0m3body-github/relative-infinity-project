"""Numerical physics checks for the queued finite pulse."""

import unittest
import numpy as np
from foundations.five_dimensional_model.clock_and_fall.charged_pair.pulse import (
    solve as s,
)


class Propagation(unittest.TestCase):
    def test_retarded_dipole(self):
        # A constant displacement established in the entire past has the static exterior.
        t = np.linspace(0, 4, 65)
        fixed = s.reference(
            t, np.ones_like(t), 0.5, 3, 1, "supported", constant_past=True
        )
        self.assertAlmostEqual(
            fixed["axial"][-1], 2 * s.G / (4 * np.pi * 2**3), places=11
        )
        self.assertAlmostEqual(
            fixed["transverse"][-1], -s.G / (4 * np.pi * 2**3), places=11
        )
        self.assertAlmostEqual(fixed["clock"][-1], 0.0, places=11)
        unsupported = s.reference(
            t, np.ones_like(t), 0.5, 3, 1, "unsupported", constant_past=True
        )
        self.assertAlmostEqual(
            unsupported["clock"][-1], -s.B / (4 * np.pi * 2**2), places=11
        )
        dynamic = s.reference(t, t, 0.5, 3, 0.8, "supported")
        self.assertTrue(np.all(dynamic["axial"][t < 1.5] == 0))
        self.assertTrue(np.all(dynamic["clock"][t < 1.25] == 0))

    def test_invariant_and_sign(self):
        for mode in ("supported", "unsupported", "driven"):
            x = s.run(32, 0.75, 3, 3, 1, mode, 1)
            self.assertLess(x["energy_error"], 1e-10)
            self.assertLess(x["gauss"], 1e-12)
            self.assertLess(x["static_charge"], 1e-12)
            self.assertAlmostEqual(
                x["mass_dipole"], float(mode == "unsupported"), places=12
            )
            self.assertEqual(x["traces"]["axial"][1], 0)
            self.assertGreater(x["peaks"]["clock"], 0)
        y = s.run(32, 0.75, 3, 3, 1, "driven", 1, impulse=-1)
        for key in x["traces"]:
            np.testing.assert_allclose(
                x["traces"][key], -np.array(y["traces"][key]), atol=1e-12
            )

    def test_refine(self):
        coarse = s.run(32, 0.75, 3, 3, 1, "supported", 1)
        fine = s.run(64, 0.75, 3, 3, 1, "supported", 1)
        for key in ("axial", "transverse", "clock", "oblique"):
            self.assertLess(fine["relative"][key], coarse["relative"][key])
        self.assertLess(fine["errors"]["clock"], fine["instant_error"]["clock"])


class PulseStudy(unittest.TestCase):
    def test_scoring_and_missing_panels(self):
        from rip_queue.field_wave import assess, combinations, combine

        panels = []
        for n in (64, 128):
            for mode in ("supported", "unsupported", "driven"):
                items = []
                for params in combinations(n, mode, True):
                    # Evaluate a small-grid panel using the production inputs.
                    item = s.run(n, 0.75, 3, 3, float(params["speed"]), mode, 1)
                    items.append((params, {"wave.json": item}))
                with self.assertRaises(ValueError):
                    assess(items[:-1], n, mode, True)
                panels.append(assess(items, n, mode, True))
        self.assertEqual(len(combine(panels, True)["sequences"]), 6)
        with self.assertRaises(ValueError):
            combine(panels[:-1], True)
