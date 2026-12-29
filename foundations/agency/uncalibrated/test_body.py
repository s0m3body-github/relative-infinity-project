from fractions import Fraction as F
import unittest

from .channel import PAIR, R, decision
from .body import events, records, pilot_value, forward, table


class Costs(unittest.TestCase):
    def test_earlier_cell(self):
        row = events((2,6))
        self.assertEqual(len(row),5)
        self.assertEqual(sum(p for p,_,_ in row),1)
        p,w,d = row[-1]
        self.assertEqual(p,R*R*F(7,10))
        self.assertEqual(w,F(11,64))
        self.assertEqual(d,tuple(decision(v)["delta"] for v in PAIR))

    def test_bank(self):
        for pat in ("III","I-I","II-","---"):
            w = records(pat)
            self.assertEqual(tuple(map(sum,zip(*w))),(1,1))
            self.assertEqual(sum(abs(a-b) for a,b in w)/2,R*R/25 if pat[0]==pat[2]=="I" else 0)

    def test_survival(self):
        self.assertEqual(sum(forward((1,3),"I",1)[0].values()),0)
        self.assertEqual(pilot_value((1,3),"III",1)["intact"],0)
        self.assertEqual(table((1,3)),(0,0))
        for z in ((8,8),(2,6),(4,5)):
            self.assertEqual(pilot_value(z,"III",0)["erased"],pilot_value(z,"---",1)["intact"])
