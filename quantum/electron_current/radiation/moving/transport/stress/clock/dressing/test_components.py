"""Signs and flat derivatives fixed before the new spectral and readout runs."""
import unittest
import numpy as np
from . import components as c, contact
from ...transverse.maxwell.refine import derivative


class Components(unittest.TestCase):
    def test_exact_cyclic_reference(self):
        for tag in ("left", "mid", "right"):
            q = contact.TRANSFERS[tag]
            ref = derivative(q, 96, 4)
            for law in ("half", "bare"):
                row = c.static(q, 96, 4, law)
                self.assertAlmostEqual(row["beat"], ref[law], delta=2e-8)
            self.assertLess(c.static(q, 96, 4, "half")["gap"], .001)

    def test_linearity_and_missing_contact(self):
        q = contact.ROOT
        response = {mode: c.static(q, 96, 4, mode)["beat"] for mode in c.METRIC}
        self.assertAlmostEqual(response["half"], response["lapse"]+response["strain"], places=8)
        self.assertGreater(abs(response["frozen"]-response["strain"]), .01)
        self.assertAlmostEqual(response["bare"], response["time"]+response["strain"], places=8)

    def test_matrix_representation(self):
        for mode in ("strain", "half", "induced"):
            p = c.Sector(contact.ROOT, 32, 4, .2, 1)
            flat, d = p.matrices(mode)
            np.testing.assert_allclose(d, d.T, atol=1e-10)
            u = p.vector
            np.testing.assert_allclose(flat@u, p.energy**2*u, atol=1e-10)
            self.assertAlmostEqual(u@d@u/(2*p.energy), p.shift(mode), places=10)
