from unittest import TestCase
from . import agreement as g


class Records(TestCase):
    def test_pair(self):
        team = g.load("X","first")
        states = g.physical(team,"X")
        self.assertAlmostEqual(g.distance(states,[3]),0)
        self.assertAlmostEqual(g.distance(states,[2,3]),1)
        self.assertAlmostEqual(g.deliver(states,True),1)
        self.assertAlmostEqual(g.deliver(states,False),.5)
