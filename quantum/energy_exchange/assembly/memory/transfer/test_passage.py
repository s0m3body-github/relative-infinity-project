"""What reaches the actual readout, including the cost of the correlated blank."""
import unittest
from itertools import permutations

from . import passage as p


class Passage(unittest.TestCase):
    def test_orders(self):
        for edges in permutations(p.TRI):
            k = 3-sum(edges[0])
            self.assertEqual(p.push("XXX", edges), (1, "I"*k+"X"+"I"*(2-k)))
            self.assertEqual(p.verify(edges)["read"], k)

    def test_coordinates(self):
        for boost in (-7, 0, 1, 5):
            for direction in (1, -1):
                e = p.events([direction*x+73 for x in p.X0], [direction*v+boost for v in p.V0])
                self.assertEqual(e, p.PATH)
        self.assertIsNone(p.events([0, 2, 4], [2, 1, 0]))

    def test_transfer(self):
        z = p.inspect(p.PATH)
        self.assertEqual(z["donor"], "C")
        self.assertEqual(z["fresh"], "D")
        self.assertFalse(z["old_joint"])
        self.assertFalse(z["unrelated"])
        self.assertEqual(z["raw_d"], 1)

    def test_initial_and_perturbed(self):
        for key, rate in (("normal", 1), ("flip", 0), ("blank", .5),
                          ("unrelated", .5), ("split", .5), ("silent", .5)):
            self.assertEqual(p.stream(key)["rate"], rate)

    def test_exchange(self):
        self.assertEqual(p.small(2)["laws"], 4)
        self.assertEqual(p.small(2)["spare"]["best"], .5)
        self.assertEqual(p.small(3)["laws"], 288)
        self.assertGreater(p.symplectic()["success"], 0)

    def test_clock(self):
        r = p.sky(0, 2)
        self.assertEqual(r["attempts"], 3*2**4)
        self.assertEqual(r["attempts"], r["valid"]+r["triples"])
