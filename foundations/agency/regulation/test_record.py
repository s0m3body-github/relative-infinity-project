"""The allowable preparation time and the full conditional law both matter."""
from fractions import Fraction as F
from unittest import TestCase

from . import record as r


class Access(TestCase):
    def test_exact_gate(self):
        for kind in ("arms", "through"):
            v = r.sample(kind, "bit0", 0)
            self.assertFalse(v["flags"])
            self.assertEqual(v["counts"], [72, 0])
        for g in r.GUESSES:
            x = r.score(g, [72, 0], [0, 72])
            self.assertEqual(F(x["symmetric"]), F(9, 128)*g)
            self.assertEqual(F(x["symmetric"]), F(x["erasure"]))
            self.assertEqual(x["met"], g <= F(8, 9))
            self.assertEqual(F(x["late"]), F(9, 256))

    def test_group_and_causal_route(self):
        self.assertEqual(r.label(1, "parity"), r.label(2, "parity"))
        self.assertNotEqual(r.label(1, "parity"), r.label(3, "parity"))
        self.assertEqual(r.lower(1024, 72), 72)
        self.assertEqual(r.lower(128, 72), 64)
        self.assertEqual(r.flight(5, 5), (0, 1))
        self.assertEqual(r.flight(5, 4), (0, 0))

    def test_quantum_record(self):
        for v in (0., .3, 4*2**.5/9, .8, 1.):
            a = r.measure(v, .47)
            self.assertAlmostEqual(a["success"], (1+(1-v*v)**.5)/2)
            self.assertLessEqual(a["fixed"], a["success"]+1e-12)
            self.assertAlmostEqual(a["success"], a["trace"])
