"""Regression cases for sharpness and for a competing four-station inequality."""

import unittest
import numpy as np
from . import bancal as b, scope as s, attainment as a, exact


class Attainment(unittest.TestCase):
    def test_strictly_four(self):
        for q in (exact.state(), a.quantum(a.HIGH)):
            self.assertGreater(exact.floor(q).sign(), 0)
            witness = a.four(q)
            self.assertEqual(witness["tight"], 4)
            self.assertLess(witness["basis"]["quiet"][0], witness["basis"]["quiet"][1])

    def test_rational_example(self):
        q = a.quantum(a.HIGH)
        self.assertAlmostEqual(float(b.score(q)), 7.3481470989, places=9)
        self.assertAlmostEqual(s.solve(q.astype(float))[0], float(exact.floor(q)))

    def test_cluster_family(self):
        for v in (0.0, 0.5, 6 / (4 + 2 * np.sqrt(2)), 0.9, 1.0):
            r = v / np.sqrt(2)
            q = v * s.cluster() + (1 - v) / 16
            p = a.completion(r, v)
            for i in (5, 6):
                np.testing.assert_allclose(p.sum(axis=i), q.sum(axis=i), atol=2e-15)
            self.assertGreaterEqual(p.min(), -1e-14)
            want = max(0.0, (r + v - 1.5) / 2)
            self.assertAlmostEqual(b.signal(p)["maximum"], want)
            self.assertAlmostEqual(s.solve(q)[0], want)

    def test_beyond_all_relabellings(self):
        top, i = a.orbit_max(a.COUNTER)
        self.assertEqual(203 * top, 1431)
        self.assertEqual(len(s.orbit()), 8192)
        q = a.quantum(a.COUNTER)
        self.assertEqual(1624 * a.cluster_floor(q), 149)
        self.assertEqual(203 * (top - 7), 10)
        self.assertAlmostEqual(s.solve(q.astype(float))[0], 149 / 1624)
        self.assertTrue(s.substitution(s.orbit()[i]))

    def test_white_threshold(self):
        for q in (exact.state(), a.quantum(a.HIGH)):
            self.assertEqual(a.threshold(q)["tight"], 32)
            with self.assertRaises(ValueError):
                a.threshold(q, columns=[])
        self.assertAlmostEqual(float(a.cluster_max()), s.scores(s.cluster()).max())

    def test_pair_invisibility_price(self):
        for q in (exact.state(), a.quantum(a.HIGH)):
            goal = 2 * exact.floor(q)
            p, info = b.best(q.astype(float), hide_pair=True)
            self.assertAlmostEqual(info["objective"], float(goal))
            self.assertLess(np.ptp(p.sum(axis=(4, 7)), axis=(0, 3)).max(), 1e-10)
            basis = b.best(q.astype(float), return_basis=True, hide_pair=True)
            self.assertTrue(exact.reconstruct(q, basis, goal)["verified"])

    def test_counter_substitution(self):
        q = a.quantum(a.COUNTER)
        t = np.empty_like(q)
        for x, y, z, w, u, h, c, d in b.bits(8):
            t[x, y, z, w, u, h, c, d] = q[1 - x, y, 1 - z, 1 - w, u, 1 - h, c, d ^ w]
        self.assertEqual(203 * b.score(t), 1431)
        self.assertAlmostEqual(b.best(t.astype(float))[1]["objective"], 149 / 1624)

    def test_exact_record(self):
        points = a.verify()
        self.assertAlmostEqual(points["zx"]["minimum"], 149 / 1624)
        self.assertEqual(points["high"]["columns"], 96)
        self.assertEqual(points["printed"]["columns"], 107)

    def test_pair_hidden_counterexample(self):
        q = a.quantum(a.COUNTER)
        p, info = b.best(q.astype(float), hide_pair=True)
        self.assertAlmostEqual(info["objective"], 149 / 1624)
        self.assertLess(np.ptp(p.sum(axis=(4, 7)), axis=(0, 3)).max(), 1e-10)
        stronger = b.best(q.astype(float), return_basis=True, hide_pair=True)
        with self.assertRaises(ValueError):
            exact.reconstruct(q, stronger, exact.E(exact.fmpq(5, 1624)))

    def test_price_curve(self):
        for q in (b.born(), a.quantum(a.HIGH).astype(float)):
            pure, _ = b.best(q, quiet=[1, 3])
            hidden, _ = b.best(q, hide_pair=True)
            floor = (b.score(q) - 7) / 16
            contrasts = []
            for axis in (0, 3):
                diffs = exact.differences(pure, axis).reshape(8, 8)
                contrasts.extend(np.abs(diffs).sum(axis=1) / 2)
            for i, tv in enumerate(contrasts):
                self.assertAlmostEqual(tv, floor if i in b.FORCED else floor / 3)
            for lam in (0.0, 0.25, 0.5, 1.0):
                mix = lam * pure + (1 - lam) * hidden
                pair = mix.sum(axis=(4, 7))
                beta = max(
                    np.abs(np.diff(pair, axis=i)).sum(axis=(-2, -1)).max() / 2
                    for i in (0, 3)
                )
                self.assertAlmostEqual(beta, lam * floor)
                self.assertAlmostEqual(b.signal(mix)["maximum"], 2 * floor - beta)

    def test_cluster_pair(self):
        p = a.completion(1 / np.sqrt(2), 1.0)
        np.testing.assert_allclose(p.sum(axis=(4, 7)), 0.25, rtol=0, atol=1e-14)
        _, info = b.best(s.cluster(), hide_pair=True)
        self.assertAlmostEqual(info["objective"], (np.sqrt(2) - 1) / 4)
