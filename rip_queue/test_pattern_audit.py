"""Small analytic controls for the grid summaries."""

import unittest

import numpy as np

from . import pattern_audit as audit


class Audit(unittest.TestCase):
    def test_limit_with_different_brightness(self):
        # At least 1/3 bright events. The limiting ratio is (3+2)/(5+2).
        cube = np.array([[[1.0], [0.0]], [[-2.0], [0.0]]])
        pairs = np.array([[[1.0, 1.0], [0.0, 0.0]], [[3.0, 5.0], [0.0, 0.0]]])
        # Bright events reduce this ratio. Require at least 1/3 of them.
        r = audit.frontier(-cube, pairs, 1.0, 0.0, 1.1)
        self.assertLess(r["low"], 5 / 7)
        self.assertGreater(r["high"], 5 / 7)
        self.assertLess(r["high"] - r["low"], 1e-5)
        self.assertLess(sum(r["maxima"]), 0)

    def test_count_search(self):
        x = np.array([[[0.1, 1.0], [0.2, 0.0]], [[1.0, 1.0], [0.3, 0.5]]])
        self.assertEqual(audit.within(x, [0.35, 1], [1.3, 1.4]), {(1, 0)})

    def test_midpoint_decoding(self):
        for i, k in enumerate(audit.ps.SHARED):
            for j in (0, 3, 64, 128, 256):
                self.assertEqual(audit.decode_fine(257 * i + j), (k, j / 128 - 1))

    def test_midpoint_replay(self):
        if not audit.sw.LOCAL.is_dir():
            self.skipTest("Stored packet data needed")
        model = audit.sw.Model(audit.sw.LOCAL)
        mix = [(128, 0, 1.0), (128, 1, 1.0)]
        v = audit.pool.replay(model, None, "34-50", mix, decoder=audit.decode_fine)
        np.testing.assert_allclose(
            v["prediction"],
            model.data["beams"]["34-50"]["scores"]["bare"]["prediction"],
            rtol=0,
            atol=2e-10,
        )
