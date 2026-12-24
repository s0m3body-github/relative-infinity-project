"""Dense and low-rank recombination must agree for all stored orientations."""

import unittest
import numpy as np
from . import resolved_audit as ra


class Direct(unittest.TestCase):
    def test_scatter(self):
        ds = ra.ds
        if not ds.sw.LOCAL.is_dir():
            self.skipTest("Needs archived hydrogen waves")
        d = ds.et.search.Detector(ds.sw.LOCAL, None, 34, 54.4)
        shape = ra.rp.SHAPES[19]
        p = ra.rp.Profile(d, shape)
        ids = np.array([0, 5, 7, 10, 26, 114, 139, 145, 176, 178, 180, 185, 188, 191])
        rates = np.geomspace(0.0001, 200, len(ids))
        a = p.inputs(ids, rates)
        expected = ra.rp.return_delta(p.b, *a)
        for h, (law, rate) in enumerate(zip(ids, rates, strict=True)):
            delta, err = ra.scatter(d.packets, 19, law, rate)
            self.assertLess(err, 1e-8)
            for k, j in enumerate(d.packets):
                np.testing.assert_allclose(
                    delta[j][0],
                    expected[h, k, :, : delta[j].shape[-1]],
                    rtol=0,
                    atol=2e-10,
                )
