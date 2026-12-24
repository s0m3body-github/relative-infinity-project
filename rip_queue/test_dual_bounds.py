"""Interval checks against sampled strengths including limiting and weak ports."""

import unittest

import numpy as np

from . import dual_bounds as db


class Bounds(unittest.TestCase):
    def test_envelope(self):
        ds = db.ds
        if not ds.sw.LOCAL.is_dir():
            self.skipTest("Needs packet data")
        d = ds.et.search.Detector(ds.sw.LOCAL, None, 34, 54.4)
        ids = np.array([0, 5, 222, 462, 495, 473, 575])
        lo = np.array([0.0, 0.9999, 0.3, 0.001, 0.1, 0.0, 0.95])
        hi = np.array([0.01, 1.0, 0.303, 0.5, 0.101, 1.0, 0.951])
        for pair in (316, 695, 892):
            p = ds.Profile(d, ds.dl.PAIRS[pair])
            test = db.Panel(p)
            a, b = test.enclose(ids, lo, hi)
            for s in np.linspace(0, 1, 11):
                x = (1 - s) * lo + s * hi
                y = p.predict(ids, (x / np.maximum(1 - x, 1e-40)) ** 4)
                ref = np.column_stack((y[:, db.ROWS], y[:, 96] / y[:, 99]))
                self.assertTrue(np.all(a <= ref + 1e-11))
                self.assertTrue(np.all(b >= ref - 1e-11))
            x = np.linspace(0.01, 0.99, len(ids))
            a, b = test.enclose(ids, x, x)
            self.assertLess(np.max(b[:, :-1] - a[:, :-1]), 0.001)

    def test_matrix_intervals(self):
        rng = np.random.default_rng(16)
        lo = rng.uniform(size=(1000, 2)) ** 4
        hi = lo + (1 - lo) * rng.uniform(size=(1000, 2)) ** 4
        z = db.ds.flight(db.ds.dl.PAIRS[316], 54.4)[1][
            rng.integers(0, len(db.ds.IDS), size=1000)
        ]
        a, b, c = db.disks(lo, hi, z)
        for t in (0.0, 1.0, rng.uniform(size=lo.shape)):
            f = db.ds.dl.response(lo + (hi - lo) * t, z)
            for (v, w), x in zip(
                [a, b, c], [f[:, 0, 0], f[:, 1, 1], f[:, 0, 1]], strict=True
            ):
                self.assertTrue(np.all(abs(x - v) <= w + 1e-10))
