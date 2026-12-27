"""Signed predictions for the outgoing data and for reference access."""
from unittest import TestCase
from itertools import permutations
import numpy as np
from . import channel as q, passage as p


class Channel(TestCase):
    def test_gate(self):
        for a in p.XZ:
            for b in p.XZ:
                s, i, j = p.pair(a, b)
                u = q.gate()
                self.assertLess(np.linalg.norm(u @ q.word(a+b) @ u.conj().T-s*q.word(i+j)), 1e-12)

    def test_orders(self):
        for edges in permutations(p.TRI):
            k = 3-sum(edges[0])
            r = q.source(edges)
            self.assertAlmostEqual(r["read"][k], 1)
            self.assertLess(r["rest"], 1e-12)
            self.assertAlmostEqual(sum(r["read"]), 2.)

    def test_receiver(self):
        for key, f, x in (("ready", 1, 1), ("equal", .5, 1), ("plus", .5, 1),
                          ("empty", .25, .5), ("opposite", 0, 0)):
            r = q.channel(key)
            self.assertAlmostEqual(r["overlap"], f)
            self.assertAlmostEqual(r["read_x"], x)
            self.assertAlmostEqual(r["return"], 1.)

    def test_copy(self):
        for key in ("ready", "equal"):
            r = q.channel(key, intervention="copy")
            self.assertAlmostEqual(r["overlap"], .5)
            self.assertAlmostEqual(r["read_x"], 1.)
            self.assertAlmostEqual(r["return"], .5)

    def test_full_motion(self):
        for op, value in (("none", 1), ("flip", 0), ("blank", .5), ("copy", 1)):
            r = q.whole("equal", op)
            self.assertAlmostEqual(r["rate"], value)
            self.assertLess(r["rest"], 1e-11)
        self.assertAlmostEqual(q.whole("empty")["rate"], .5)
