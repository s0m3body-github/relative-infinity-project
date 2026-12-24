import unittest
import numpy as np
from gravity.orbits.s2_redshift.centre import radio as r
from . import closure as c


class Triangles(unittest.TestCase):
    def test_orientation(self):
        y = r.archive(r.TRAIN)
        t = c.triangles(y)
        np.testing.assert_array_equal(t[c.TRAIN], r.triples(y))
        self.assertEqual(len(t), 35)
        self.assertGreater(sum(c.separate(k) for k in t), 0)
        # A separate triangle must not reuse either end of any training baseline as a pair.
        self.assertFalse(c.separate(("AA", "AZ", "SP")))
        self.assertTrue(c.separate(("AA", "AP", "SP")))
        gains = {k: np.exp(1j * i) for i, k in enumerate(sorted(set(y.t1 + y.t2)))}
        zz = y.z * np.array([gains[a] * np.conj(gains[b]) for a, b in zip(y.t1, y.t2)])
        np.testing.assert_allclose(
            c.product(zz, t[c.TRAIN]), c.product(y.z, t[c.TRAIN]), atol=1e-14
        )
        self.assertEqual(c.pick(zz, y, t[c.TRAIN]), 1)
        self.assertEqual(c.pick(zz.conj(), y, t[c.TRAIN]), -1)
        for j in c.CANON:
            a, b = r.ASYM[j]
            self.assertLess(b, 180)

    def test_incomplete(self):
        with self.assertRaises(ValueError):
            c.reduce_panel("harmonic", "primary", [])
        with self.assertRaises(ValueError):
            c.compare([])
