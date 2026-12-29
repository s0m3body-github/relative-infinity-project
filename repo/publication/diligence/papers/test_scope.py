"""Independent checks for the four-contrast lower bound and its scope."""

import unittest
import numpy as np
from . import bancal as b, scope as s


class Scope(unittest.TestCase):
    def test_orbit(self):
        q = b.born()
        score = b.score(q)
        self.assertAlmostEqual(s.scores(q).max(), score)
        exchange = q.transpose(0, 2, 1, 3, 4, 6, 5, 7)
        self.assertAlmostEqual(b.score(exchange), -1.256007, places=6)
        self.assertAlmostEqual(s.scores(exchange).max(), score)
        self.assertAlmostEqual(s.solve(exchange)[0], (score - 7) / 16)

    def test_projection(self):
        for q in (b.born(), np.full((2,) * 8, 1 / 16)):
            p, info = b.best(q)
            cost, dual = s.solve(q)
            self.assertAlmostEqual(cost, info["objective"])
            self.assertAlmostEqual(cost, dual @ s.moments(q))
            self.assertLessEqual(s.scores(q).max(), 7 + 16 * cost + 1e-10)
            self.assertAlmostEqual(b.signal(p)["maximum"], cost)

    def test_quantum(self):
        q = s.exposed(s.S, np.full(4, np.pi / 2))[0]
        self.assertGreater(b.score(q), 7.2)
        self.assertLess(b.signal(q)["maximum"], 2e-14)
        np.testing.assert_allclose(s.probabilities(s.moments(q)), q, atol=1e-14)

    def test_cluster(self):
        q = s.cluster()
        self.assertAlmostEqual(s.lc_score() @ s.moments(q), 4 + 2 * np.sqrt(2))
        cost = (np.sqrt(2) - 1) / 4
        self.assertAlmostEqual(b.best(q)[1]["objective"], cost)
        self.assertAlmostEqual(s.solve(q)[0], cost)
        self.assertLess(s.scores(q).max(), 7 + 16 * cost)

    def test_signed_extension(self):
        # Both bipartite PR boxes share A, with D fixed. They have no joint
        # no-signalling realization, but the signed extension preserves both.
        p = np.zeros((2,) * 8)
        for x, y, z, w, a in b.bits(5):
            p[x, y, z, w, a, a ^ (x * y), a ^ (x * z), 0] = 0.5
        t = s.extension(p)
        self.assertLess(t.min(), 0)
        self.assertEqual(b.signal(t)["maximum"], 0)
        for i in (5, 6):
            np.testing.assert_array_equal(p.sum(axis=i), t.sum(axis=i))
        self.assertEqual(b.score(p) - 7, 8 * (b.deviation(p) - b.witness(p)))
        self.assertAlmostEqual(s.solve(p)[0], 1)
        p[0, 0, 0, 0, 0, 0, 0, 0] += 0.01
        with self.assertRaises(ValueError):
            s.solve(p)
