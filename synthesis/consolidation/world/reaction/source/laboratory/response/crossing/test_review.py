"""Keep retrospective testing distinct from the original pointwise decisions."""
import unittest
import numpy as np
from . import review as r, common as c


class Review(unittest.TestCase):
    def test_reserved(self):
        changed = c.BASE.copy()
        changed[-1,1] += 10.
        z,w = c.pulls(c.BASE),c.pulls(changed)
        self.assertNotEqual(z[21],w[21])
        self.assertNotEqual(z[23],w[23])
        for mask in r.KEEP.values():
            self.assertFalse(any(mask[20:]))
            np.testing.assert_array_equal(z[mask],w[mask])

    def test_priority(self):
        m = r.phase_metrics(c.BASE[None])
        self.assertAlmostEqual(m["primary"][0],2.341245819,places=7)
        self.assertAlmostEqual(m["all"][0],3.38330553,places=7)
        self.assertAlmostEqual(m["last"][0],2.289407,places=5)
        self.assertGreater(m["stat"][0],m["primary"][0])
        self.assertEqual(len(r.reference_channels()),6)

    def test_certainty(self):
        q = c.BASE.copy()
        # Statistical errors alone when varying a common position.
        q[5,1] = c.Y[21]+2.1*c.SE[21]
        m = r.phase_metrics(q[None])
        self.assertLess(m["primary"][0],2)
        self.assertGreater(m["stat"][0],2)
