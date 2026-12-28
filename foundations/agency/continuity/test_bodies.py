from fractions import Fraction as F
import unittest

from . import bodies as lab


class TwoBodies(unittest.TestCase):
    def test_timing(self):
        for when in lab.TIMES[1:]:
            sender = lab.scan(8,8,fee=when)
            joint = lab.value(sender["send"], F(2,3))*lab.scan(8,8)["life"]
            target = F(4495,6144) if when in ("early","before_cap") else F(5487,8192)
            self.assertEqual(joint, target)
            for k in (0,1):
                self.assertEqual(lab.pair(when,k,F(2,3))["score"], joint)
        self.assertGreater(F(4495,6144),lab.scan(8,8)["own"])
        self.assertLess(F(5487,8192),lab.scan(8,8)["own"])

    def test_ambiguity(self):
        low, high = [lab.scan(e,8) for e in (7,8)]
        self.assertEqual(low["life"],high["life"])
        self.assertEqual(high["life"],F(31,32))
        self.assertEqual(low["own"],F(1635,2048))
        self.assertEqual(high["own"],F(46123,65536))
        for mode in ("pulse","drain"):
            self.assertEqual(lab.scan(8,8,sensor=mode)["own"],low["own"])
            self.assertEqual(lab.scan(8,8,sensor=mode,error=F(1,2))["own"],high["own"])

    def test_allocation(self):
        self.assertEqual(lab.allocate(10, fixed=5)["tie"], F(1776,2401))
        self.assertIsNone(lab.allocate(10)["tie"])
        self.assertEqual(lab.allocate(10)["send1"],F(5537,8192))
        self.assertEqual(lab.allocate(14)["tie"], F(1286,1519))
        self.assertEqual(lab.allocate(16)["tie"], F(4793,6076))
