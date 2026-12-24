"""Independent spin and elastic readouts, including the zero-return limit."""

import unittest
import numpy as np
from . import resolved_spin as rs


class Spin(unittest.TestCase):
    def test_width(self):
        a = np.array([[[3.0, 1.0], [2.0, 2.0], [5.0, 7.0]]])
        q = rs.asymmetry(rs.fold(a))
        self.assertAlmostEqual(q[0], 0.0)
        with self.assertRaises(ValueError):
            rs.asymmetry(np.array([1.0, -2.0]))

    def test_angular(self):
        ds = rs.ds
        if not ds.sw.LOCAL.is_dir():
            self.skipTest("Needs archived hydrogen waves")
        d = ds.et.search.Detector(ds.sw.LOCAL, None, 34, 100)
        t = rs.rp.Profile(d, rs.rp.SHAPES[19])
        law = np.array([103, 150, 191])
        a = t.inputs(law, np.array([0.0, 0.05, 1.0]))
        delta = rs.rp.return_delta(t.b, *a)
        y = rs.elastic(d, delta)
        det = ds.sw.ar.laws.Detector(34, 100, d.packets)
        for i in range(len(law)):
            changes = {
                j: delta[i : i + 1, k, :, : len(w["labels"])]
                for k, (j, w) in enumerate(d.packets.items())
            }
            z = det.predict(changes)
            np.testing.assert_allclose(y[i], z[25:], rtol=0, atol=1e-10)
