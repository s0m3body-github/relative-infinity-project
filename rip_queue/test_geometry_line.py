"""Half-return phase at the proposed distance and width of its variation."""

import unittest
import numpy as np
from . import geometry_line as gl


class Line(unittest.TestCase):
    def test_energy(self):
        e = gl.crossing(0.375, gl.SHORT)
        self.assertAlmostEqual(e, 54.39438272, places=7)
        self.assertAlmostEqual(gl.phase(e, 0.375, gl.SHORT), 3 * np.pi)
        a = 0.002
        lo, hi = gl.half(0.375, gl.SHORT, a)
        self.assertLess(lo, e)
        self.assertGreater(hi, e)
        for t in (lo, hi):
            self.assertAlmostEqual(
                abs(np.tan(gl.phase(t, 0.375, gl.SHORT))), a, places=12
            )

    def test_packet(self):
        energy = 54.4
        gap = 0.375
        phi = gl.phase(energy, gap, gl.SHORT)
        a = 0.02
        r = (1 - a) / (1 + a)
        p = np.exp(2j * phi)
        change = (r - p) / (1 - r * p) - 1.0
        self.assertAlmostEqual(0.25 * abs(change) ** 2, gl.intensity(a, phi))
        self.assertAlmostEqual(gl.intensity(a, 3 * np.pi), 1.0)

    def test_grid(self):
        energies = gl.grid()
        self.assertEqual(len(energies), 198)
        self.assertGreater(min(np.diff(energies)), 1e-10)
        self.assertIn(gl.crossing(0.375, gl.SHORT), energies)
