"""Recombine independent spin sectors and test a numerical separator."""

import unittest

import numpy as np

from . import pattern_bounds as pb
from . import pattern_spin as ps
from . import pattern_sweep as sw


class SectorSum(unittest.TestCase):
    def test_strict_separation(self):
        # Even with independent mixing, u and v cannot both reach 1.
        a = np.array([[0, 0.6], [0.6, 0]])
        c = np.array([[1.0, 0.0], [0.0, 1.0]])
        result = ps.separate(a, a, c, np.ones(2))
        self.assertAlmostEqual(result["margin"], 0.4)
        self.assertIsNone(ps.separate(2 * a, 2 * a, c, np.ones(2)))

    def test_separate_exchange(self):
        if not sw.LOCAL.is_dir():
            self.skipTest("Stored packets needed")
        d = pb.Detector(sw.LOCAL)
        cuts, edges, names = ps.tests(d)
        self.assertEqual(len(names), len(edges))
        self.assertEqual(len(edges), len(cuts))
        for law in sw.LAWS[:4]:
            z = ps.both(d, law, [-0.1, 0.0, 0.1])
            for i, t in enumerate((-0.1, 0.0, 0.1)):
                delta, _ = sw.changes(d.packets, sw.kernels(law, 54.4), [t])
                amp = d.detector.amplitudes(delta)[0]
                expected = d.counts(abs(amp[d.ix, 1:]))
                np.testing.assert_allclose(
                    z[i].sum(axis=0)[: len(expected)], expected, atol=2e-12, rtol=0.0
                )
