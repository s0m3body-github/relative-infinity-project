"""The spatial reduction must reproduce the real-space update including feedback."""

import unittest
import numpy as np
from . import modes as m, solve


class Modal(unittest.TestCase):
    def test_exact_reduction(self):
        for mode, speed, n, temporal in (
            ("supported", 1, 32, 1),
            ("unsupported", 0.8, 48, 2),
            ("driven", 0.8, 64, 1),
        ):
            a = solve.run(n, 0.5, 6, 7, speed, mode, temporal)
            b = m.run(n, 0.5, 6, 7, speed, mode, temporal, "nearest")
            for k, x in a["traces"].items():
                np.testing.assert_allclose(x, b["traces"][k], rtol=0, atol=2e-12)
            self.assertAlmostEqual(a["external_work"], b["external_work"], places=11)
            self.assertAlmostEqual(a["mass_dipole"], b["mass_dipole"], places=12)

    def test_bounds_and_sign(self):
        with self.assertRaises(ValueError):
            m.run(32, 0.75, 3, 3, 1, "supported", 1, "fourth")
        for rule, temporal in (("balanced", 1), ("fourth", 2)):
            for mode in ("driven", "unsupported", "supported", "flexible"):
                args = (32, 0.75, 3, 3, 0.8, mode, temporal, rule)
                w = m.run(*args)
                self.assertLess(w["energy_error"], 1e-10)
                self.assertLess(w["gauss"], 1e-10)
                self.assertLess(abs(w["static_charge"]), 1e-10)
                self.assertAlmostEqual(
                    w["mass_dipole"], float(mode == "unsupported"), places=12
                )
                if mode == "flexible":
                    neg = m.run(*args, impulse=-1)
                    self.assertGreater(m.peak(w["traces"]["u"]), 0.001)
                    self.assertLess(abs(w["support_dipole"]), 1e-11)
                    for k, x in w["traces"].items():
                        np.testing.assert_allclose(
                            x, -np.array(neg["traces"][k]), rtol=0, atol=2e-12
                        )

    def test_second_displacement_alone(self):
        t = np.linspace(0, 4, 513)
        u = t * np.exp(-t)
        a = m.prediction(t, u * 0, u, 0.5, 6, 1, "flexible")
        b = solve.reference(t, u, m.SHELL, 6, 1, "supported")
        for k in ("clock", "slant_clock"):
            np.testing.assert_allclose(a[k], b[k], atol=1e-13)
        self.assertEqual(m.peak(a["axial"]), 0)

    def test_refine(self):
        for mode in ("flexible", "supported"):
            coarse, fine = [
                m.run(n, 0.75, 3, 3, 0.8, mode, 2, "fourth") for n in (64, 128)
            ]
            for k in solve.SENSORS:
                self.assertLess(fine["relative"][k], coarse["relative"][k])
