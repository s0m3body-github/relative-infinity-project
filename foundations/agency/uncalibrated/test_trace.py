from fractions import Fraction as F
import unittest

from .channel import PAIR, R, decision
from .body import table,pilot_value
from .trace import Operator, agreement


class Record(unittest.TestCase):
    def test_information(self):
        for v in ("unknown","relative","fast","slow"):
            o = Operator(v)
            for x in (-1,1):
                self.assertEqual(o.mark((x,))[0],F(1,2))
        for g in PAIR:
            self.assertEqual(agreement((g,),())[0],decision(g)["delta"])
        self.assertEqual(agreement(PAIR,())[0],0)
        self.assertGreater(agreement(PAIR,(1,))[0],0)
        self.assertLess(agreement(PAIR,(-1,))[0],0)

    def test_old_interface(self):
        r = Operator("relative")
        for z in ((8,8),(3,5),(6,2)):
            self.assertEqual(r.end(z,())[0],table(z)[0])
            self.assertEqual(r.plan(z,(),3)[1],pilot_value(z,"III",1)["intact"])
            self.assertEqual(r.plan(z,(),3)[2],pilot_value(z,"III",1)["donor"])
