from fractions import Fraction as F
import unittest

from .model import ROUTES, audit, channel, measure


class Assignment(unittest.TestCase):
    def test_irrelevant_openness_and_internal_action(self):
        for route,target in zip(("loop","silent","hold","filtered"),(F(3,8),F(3,8),0,0)):
            self.assertEqual(measure(F(1,4),1,route)["score"],target)
        self.assertEqual(measure(F(1,2),1,"loop")["control"],0)
        self.assertEqual(measure(F(1,4),1,"filtered")["openness"],0)
        self.assertEqual(measure(F(1,4),1,"hold")["openness"],F(3,4))

    def test_knowledge_and_access(self):
        p = F(1,4)
        for route in ROUTES:
            self.assertEqual(measure(p,0,route)["score"],0)
            for m in (0,1):
                self.assertEqual(channel(p,0,route,m),channel(p,1,route,m))
        self.assertEqual(measure(p,0,"loop")["tap"],1)
        self.assertEqual(measure(p,1,"loop")["tap"],F(5,8))
        self.assertEqual(measure(p,F(1,2),"loop")["score"],F(3,16))

    def test_no_outgoing_movement(self):
        s = audit(F(1,4),F(1,2),"silent",2)
        self.assertEqual(s["policies"],8)
        self.assertEqual(s["score"],F(3,16))
        self.assertGreater(s["records"],0)

    def test_probabilities(self):
        for p,a in ((-1,0),(2,0),(F(1,2),2)):
            with self.assertRaises(ValueError):
                measure(p,a,"loop")
