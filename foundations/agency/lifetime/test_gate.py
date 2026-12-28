from fractions import Fraction as F
import unittest

from .planner import Planner
from .forward import play


class Gate(unittest.TestCase):
    def test_learn_from_survival(self):
        agent = Planner(6,(12,16))
        # An energy outcome at port zero implies K=T here. A hit fixes T.
        self.assertEqual(agent.posterior(3,8,(1,1,1,1),(1,1,1,0),5,6),(3,0,4,0))
        self.assertEqual(agent.posterior(3,8,(1,1,1,1),(1,1,0,0),5,6),(1,4,0,4))

    def test_wires(self):
        agent = Planner(6,(12,16))
        for h in (1,2,3):
            values = agent.pair(3,8,h,(1,1,1,1))
            for i in (0,1):
                ends = [F(play(agent,(3,8),h,q,force=i)["end"]) for q in (12,16)]
                self.assertEqual(sum(ends)/2,values[i])
