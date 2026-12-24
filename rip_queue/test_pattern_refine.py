"""Half-step searches must include a direct comparison to the full detector."""

import unittest

import numpy as np

from . import pattern_refine as r
from . import pattern_spin as ps


class Midpoints(unittest.TestCase):
    def test_midpoints(self):
        combined = np.sort(np.r_[ps.GRID, r.MID])
        np.testing.assert_array_equal(combined, np.linspace(-1, 1, 257))

    def test_single_law(self):
        if not ps.sw.LOCAL.is_dir():
            self.skipTest("Stored packet data needed")
        r.init(ps.sw.LOCAL, None, 34)
        data = r.run(12)
        self.assertEqual(data.shape, (128, 2, 106 + 67, 2))
        for i in [3, 65, 123]:
            for e, sl in [(54.4, slice(0, 106)), (50, slice(131, 159))]:
                det = ps.sw.ar.laws.Detector(
                    34, e, ps.sw.ar.laws.load(ps.sw.LOCAL, 34, e)
                )
                delta, _ = ps.sw.changes(
                    det.packets, ps.sw.kernels(ps.sw.LAWS[12], e), [r.MID[i]]
                )
                counts = data[i, :, sl, :].sum(axis=0)
                np.testing.assert_allclose(
                    counts[:, 0] / counts[:, 1],
                    det.predict(delta),
                    atol=2e-10,
                    rtol=0.0,
                )
