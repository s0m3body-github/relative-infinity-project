"""The primary measurement sees only the carrier. Keep the odd and broken controls."""
import unittest
import numpy as np
from .. import collision as c
from .. import phase as p
from . import write as w


class Write(unittest.TestCase):
    def test_explicit_spin(self):
        for h in (0., .5, 2., 8.):
            self.assertLess(w.direct_check(12, h), 1e-10)

    def test_dark(self):
        a = p.launch(64, .4, 3.)
        z = (a-p.reflect(a))/np.sqrt(2)
        out, _ = w.evolve(z, 2., [7.])
        self.assertLess(c.norm2(out[1][0]), 1e-20)

    def test_ramsey(self):
        a = p.launch(64, .4, 3.)
        v, _ = w.evolve(a, 2., [7.])
        even = c.norm2((v[1][0]+p.reflect(v[1][0]))/np.sqrt(2))
        self.assertGreater(even, 1e-9)
        for phi in (0., .6, 1.4, np.pi):
            z = (a+np.exp(1j*phi)*p.reflect(a))/np.sqrt(2)
            y, _ = w.evolve(z, 2., [7.])
            self.assertAlmostEqual(c.norm2(y[1][0]), even*np.cos(phi/2)**2, places=12)

    def test_collection(self):
        self.assertLess(w.extract_check(7), 1e-13)

    def test_no_write(self):
        row = w.trial(128, 12, .55, 0., True)
        self.assertFalse(row["flags"])
        for x in row["trace"]:
            self.assertEqual(x["even"]["mark"], 0.)
            self.assertEqual(x["odd"]["mark"], 0.)
