"""The apparatus has no membership map. Membership is inferred by payload pulses."""
import unittest
import numpy as np
from . import ring as r


class Contacts(unittest.TestCase):
    def test_facing(self):
        offers = np.array([[[0, 1], [1, 0], [1, 1], [1, 0]]], dtype=bool)
        q = np.zeros_like(offers, dtype=np.uint8)
        prior = np.zeros_like(offers)
        g = r.update(prior, offers, q, 1-q, "live")
        self.assertEqual(g.tolist(), [[[False, True], [True, False], [False, True], [True, False]]])
        self.assertEqual(r.pulse(g).tolist(), [[3, 3, 12, 12]])
        self.assertTrue(np.array_equal(g, r.update(g, offers, 1-q, q, "live")))
        copy = r.update(prior, offers, q, q, "live")
        self.assertTrue(np.array_equal(copy, offers))
        self.assertTrue(np.array_equal(r.pulse(copy), r.pulse(g)))

    def test_exhaustive(self):
        for n in (4, 6):
            row = r.initial(n)
            self.assertFalse(row["flags"])
            self.assertEqual(row["mutual"], n*4**(n-1))
            self.assertEqual(row["patterns"], 2**n)

    def test_homogeneous(self):
        data = r.batch(6, 2, "uniform", 64)
        self.assertFalse(data["flags"])
        for row in data["before"].values():
            self.assertEqual(row["partial"], 0)

    def test_locality(self):
        for kind in r.KINDS:
            self.assertFalse(r.batch(4, 1, kind, 32)["flags"])
