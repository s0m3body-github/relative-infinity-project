from unittest import TestCase
from . import counting as x, certificate as c


class Occupation(TestCase):
    def test_atoms_and_endpoints(self):
        self.assertEqual(x.PATTERNS, ((1,0,0,0),(1,1,0,0),(0,1,1,0),(0,0,1,1),(0,0,0,1)))
        self.assertEqual(x.incidence(36), (.5,1.,.5,0.))

    def test_reject_invalid_randomization(self):
        bad = [[0]*5, [x.UNIT,1,0,0,0]]
        with self.assertRaises(ValueError):
            x.primal(c.load("40"),1,0,1,bad)

    def test_no_phase_channel(self):
        rows = x.channel(10, None)
        self.assertTrue(all(x.overlaps(y) for x,y in zip(rows[0],rows[2])))
        self.assertFalse(x.feasible(c.load("40"),1,None,10))
