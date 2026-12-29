"""Specification for the four-station review exercise."""

import unittest
import numpy as np
from . import bancal as b


class TestBancal(unittest.TestCase):
    def test_published_state(self):
        q = b.born()
        self.assertAlmostEqual(b.score(q), 7.2014, places=4)
        self.assertLess(abs(8 * b.witness(q) + b.score(q) - 7), 1e-12)
        self.assertTrue(np.all(q >= 0))
        self.assertLess(b.signal(q)["maximum"], 1e-12)
        np.testing.assert_allclose(q.sum(axis=(4, 5, 6, 7)), 1, atol=1e-13, rtol=0)

    def test_local_controls(self):
        local = b.controls()
        self.assertEqual(local["maximum"], 7)
        self.assertEqual(local["minimum_I"], 0)
        self.assertEqual(local["maximum_identity_error"], 0)
        self.assertEqual(local["minimum_CH"], 0)
        self.assertEqual(local["directions"], 64)
        self.assertLess(local["direction_error"], 1e-13)

    def test_order_and_geometry(self):
        q = b.born()
        self.assertTrue(all(b.geometry().values()))
        self.assertFalse(b.geometry(speed=6)["ad_reachable"])
        self.assertLess(b.orders(q)["error"], 1e-13)
        self.assertEqual(b.orders(q)["orders"], 24)

    def test_forced_change(self):
        q = b.born()
        p = b.disconnected(q)
        d = b.diagnostics(p, q)
        self.assertLess(d["error"], 1e-12)
        self.assertGreaterEqual(d["I"], 0)
        self.assertGreater(d["maximum"], (b.score(q) - 7) / 16)
        self.assertLess(d["single"], 1e-13)
        for key in ("A", "D"):
            self.assertGreater(d[key]["event_gap"], 0)
            self.assertLessEqual(d[key]["event_gap"], d[key]["tv"] + 1e-13)
        blank = np.full(q.shape, 1 / 16)
        self.assertEqual(b.signal(b.disconnected(blank))["maximum"], 0)

    def test_best_local_completion(self):
        q = b.born()
        p, solver = b.best(q)
        self.assertLess(solver["residual"], 1e-8)
        d = b.diagnostics(p, q)
        self.assertLess(d["error"], 1e-8)
        self.assertGreaterEqual(d["maximum"] + 1e-9, (b.score(q) - 7) / 16)
        self.assertAlmostEqual(d["maximum"], solver["objective"], places=8)
        self.assertLessEqual(
            d["maximum"], b.signal(b.disconnected(q))["maximum"] + 1e-9
        )


if __name__ == "__main__":
    unittest.main()
