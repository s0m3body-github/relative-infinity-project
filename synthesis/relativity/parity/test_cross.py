import unittest
import numpy as np
from gravity.orbits.s2_redshift.centre import dynamics as d


class Contact(unittest.TestCase):
    def test_isotropic(self):
        for u in (0.0, 0.00031, 0.2, 0.6, 1.3):
            f, h, a, b = d.local("alternating", u)
            self.assertAlmostEqual(f**2, 1 - 2 * u / h)
            self.assertAlmostEqual(1 - u * b, f)
            np.testing.assert_allclose((f, h, a, b), d.local("gr", u), rtol=5e-14)
        self.assertAlmostEqual(d.critical("alternating")[1], 3 * np.sqrt(3), places=11)

    def test_no_swapping(self):
        from . import cross

        a = cross.static()
        self.assertFalse(a["exp"]["sgr"])
        self.assertTrue(a["exp"]["m87"])
        self.assertTrue(a["harmonic"]["sgr"])
        self.assertFalse(a["harmonic"]["m87"])
        self.assertTrue(a["alternating"]["sgr"] and a["alternating"]["m87"])
        with self.assertRaises(ValueError):
            cross.join([])
