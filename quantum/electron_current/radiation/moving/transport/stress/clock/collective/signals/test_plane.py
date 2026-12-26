"""Propagation, work and the signed adverse controls."""
import unittest
import numpy as np
from . import plane


class Transfer(unittest.TestCase):
    def test_components(self):
        a = plane.axes("icosa")
        m = np.arange(9.).reshape(3, 3)
        m += m.T.copy()
        p = np.array([4., 1., 5.])
        record = plane.encode(2., p, m, a)
        e, q, stress = plane.decode(record, a)
        self.assertAlmostEqual(e, 2.)
        np.testing.assert_allclose(q, p, atol=1e-12)
        np.testing.assert_allclose(stress, m, atol=1e-12)
        self.assertAlmostEqual(plane.pair(record, record),
                               2*(4-2*p@p+np.sum(m*m))-(2-np.trace(m))**2)

    def test_positive_and_negative(self):
        for label in plane.KINDS:
            row = plane.trial(label, 1, 8)
            self.assertLess(row["before"], 1e-12)
            self.assertLess(row["balance"], 1e-8)
            if label == "broken":
                self.assertLess(row["flux"], 0.)
                self.assertGreater(row["constraint"], .01)
            elif label in ("trace", "long"):
                self.assertAlmostEqual(row["flux"], 0.)
            else:
                self.assertGreater(row["flux"], .01)
                self.assertLess(row["constraint"], 1e-8)

    def test_resolution(self):
        sample = plane.trial("mixed", 3, 32)
        self.assertLess(sample["continuum"], .01)
        self.assertLess(sample["characteristic"], 1e-10)
        self.assertLess(sample["bound"], .01)

    def test_detector_matches_the_link_energy(self):
        trial = plane.trial("tensor", 0, 8)
        self.assertAlmostEqual(trial["old_flux"], 5.973713607556151)
        self.assertAlmostEqual(trial["old_flux"]-trial["flux"], .17423414437694)
        self.assertAlmostEqual(trial["flux"], trial["work"])
        self.assertLess(trial["correction_error"], 1e-10)
