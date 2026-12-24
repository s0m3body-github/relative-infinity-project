"""Cross-energy comparisons use absolute counts including the original training panel."""

import unittest

import numpy as np

from . import pattern_sweep as sw
from . import pattern_transfer as pt


class Counts(unittest.TestCase):
    def test_baseline_and_control(self):
        if not sw.LOCAL.is_dir():
            self.skipTest("Stored packet data needed")
        model = sw.Model(sw.LOCAL)
        for e, size in ((100, 25), (50, 28), (54, 14)):
            det = model.beams[f"34-{e}"][-1]
            f = np.array([0.0, -0.125])
            law = sw.LAWS[12]
            data = pt.Sums(sw.LOCAL, None, 34, e).batch(law, f)
            self.assertEqual(data.shape, (2, 2, size))
            for i, t in enumerate(f):
                z, _ = sw.changes(det.packets, sw.kernels(law, e), [t])
                np.testing.assert_allclose(
                    data[i].sum(axis=0), det.predict(z)[:size], atol=2e-10, rtol=0
                )
