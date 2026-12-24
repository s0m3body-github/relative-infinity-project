"""Independent spin budgets and replay against the archived detector."""

import unittest

import numpy as np

from . import pattern_pool as p
from . import pattern_sweep as sw


class Pool(unittest.TestCase):
    def test_coupling(self):
        components = [(0, 0, 0.1), (2, 0, 0.9), (3, 1, 0.6), (0, 1, 0.4)]
        pairs = p.couple(components)
        self.assertAlmostEqual(sum(x for _, _, x in pairs), 1)
        for i, s, f in components:
            self.assertAlmostEqual(sum(z[2] for z in pairs if z[s] == i), f)
        with self.assertRaises(ValueError):
            p.couple(components[:-1])

    def test_replay(self):
        if not sw.LOCAL.is_dir():
            self.skipTest("Stored packet data needed")
        model = sw.Model(sw.LOCAL)
        for key in ["34-54.4", "36-16.5", "34-50", "36-100"]:
            n, e, packets, det = model.beams[key]
            law = sw.LAWS[3]
            delta, _ = sw.changes(packets, sw.kernels(law, e), [0.125])
            direct = p.Readout(n, e, det.run, packets, det.det)
            y = direct.counts(delta)
            np.testing.assert_allclose(
                y[:, 0] / y[:, 1], det.predict(delta), atol=2e-10, rtol=0.0
            )

    def test_indices(self):
        for i in range(len(p.ps.SHARED)):
            law, f = p.decode(129 * i + 64)
            self.assertEqual(law, p.ps.SHARED[i])
            self.assertEqual(f, 0)
        self.assertFalse(any(sw.LAWS[p.decode(i)[0]].slow for i in p.select("instant")))
        self.assertTrue(
            all(sw.LAWS[p.decode(i)[0]].slow > 0 for i in p.select("delayed"))
        )
        self.assertEqual(len(p.select("positive")), 444 * 65)

    def test_incoherent_baseline(self):
        if not sw.LOCAL.is_dir():
            self.skipTest("Stored packet data needed")
        model = sw.Model(sw.LOCAL)
        mix = [(64, 0, 1.0), (64, 1, 0.65), (193, 1, 0.35)]
        b = p.replay(model, None, "34-54.4", mix)
        ref = model.data["beams"]["34-54.4"]["scores"]["bare"]
        np.testing.assert_allclose(
            b["prediction"], ref["prediction"], atol=2e-10, rtol=0.0
        )
        np.testing.assert_allclose(
            b["third"]["prediction"], ref["third"]["prediction"], atol=2e-10, rtol=0.0
        )
        self.assertAlmostEqual(b["james_signed"], (b["prediction"][105] - 2.13) / 0.213)

    def test_two_row_separator(self):
        # The best point on one axis fails the other. Different spin budgets.
        v = np.array([[[1.0, -2.0], [0.0, 0.0]], [[-2.0, 1.0], [0.0, 0.0]]])
        self.assertAlmostEqual(p.two_row(v)["upper"], -0.5, places=6)
        self.assertIsNone(p.two_row(v + 1))
