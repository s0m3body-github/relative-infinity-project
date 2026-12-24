"""Known packet symmetries, preparation costs and withheld temporal observations."""
import unittest
import numpy as np
from . import independent as s, beat


class Independent(unittest.TestCase):
    def test_preparation(self):
        n = 16
        x = s.o.g.m.grid(n, 60)
        z = s.prepare(x, n, 0)
        self.assertAlmostEqual(np.sum(abs(z)**2)/n, 2.4)
        w = s.prepare(x, n, 17)
        np.testing.assert_allclose(abs(w), abs(z))
        np.testing.assert_allclose(w[:, ::-1], s.prepare(x, n, 34))
        for law in ("0", "linear"):
            a, b = z.copy(), w.copy()
            for f in (a, b):
                s.o.advance(f, n, law, 2*n, 52*n+1)
            np.testing.assert_allclose(abs(a), abs(b), atol=1e-12)

    def test_shared_linear_propagation(self):
        n = 16
        x = s.o.g.m.grid(n, 160)
        z = s.prepare(x, n, 81)
        s.o.advance(z, n, "linear", n*8, 52*n+1)
        np.testing.assert_allclose(s.linear(n, (8,))[81, 0], s.record(z, n), atol=1.e-9)

    def test_integer_witnesses(self):
        values = np.array([[0, 0], [0, 3], [3, 0], [3, 3.]])
        self.assertEqual(s.certificate(values, 1.)["bits"], [2, 2])
        self.assertEqual(s.certificate(values, 2.)["bits"], [0, 0])
        self.assertEqual(s.certificate(values, 1.5, .05)["bits"], [0, 2])

    def test_two_rates(self):
        t = np.arange(800, 1601)
        w = [.952, .992]
        y = np.exp(-1j*np.outer(t, w)) @ np.array([[1., .5j], [.3j, .7]])
        self.assertLess(beat.project(t, y, w)["held_out"], 1e-10)
        self.assertGreater(beat.project(t, y, w[:1])["held_out"], .1)
        y[t >= 1200] *= -1
        self.assertAlmostEqual(beat.project(t, y, w)["held_out"], 2.)
