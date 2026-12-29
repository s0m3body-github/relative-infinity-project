"""Check both the physical path and a delayed return invisible to a steady calibration."""
from itertools import product
import unittest
from .echo import actor, polynomial, gain, compare


class Feedback(unittest.TestCase):
    def test_return_line(self):
        for d in (1,3,20,33):
            bits = [0,1]*90
            previous = [0]*d
            tape = actor(bits,previous)["sent"]
            trace = actor(bits,previous,replay=tape)
            fault = actor(bits,previous,replay=tape,fault=("return",7))
            gaps = [i-7 for i,(a,b) in enumerate(zip(trace["route"],fault["route"])) if a!=b]
            self.assertEqual(gaps,[i for i in range(len(bits)-7) if i%(d+1) in (0,d)])

    def test_removal(self):
        for init,request in product((0,1), repeat=2):
            v = compare(init,request)
            self.assertEqual(v["changes"],[20,0,20,20,0])
            self.assertEqual(v["answers_changed"],[0]*5)

    def test_order(self):
        for k in (0,1):
            taps = polynomial(k)
            self.assertEqual(len(taps),11+k)
            for hz in range(1-k,6):
                self.assertLess(gain(taps,hz),1e-12)

    def test_history(self):
        for stream in product((0,1),repeat=5):
            periodic = actor(stream*2,stream)
            self.assertEqual(periodic["route"],[0]*10)
            measured = actor(stream,(0,)*5)
            self.assertEqual(measured,actor([0]*5,(0,)*5,sealed=stream))
            for link in ("request","return"):
                changed = actor(stream,(0,)*5,fault=(link,2))
                self.assertEqual(measured["route"][:2],changed["route"][:2])
                self.assertNotEqual(measured["route"][2],changed["route"][2])
                self.assertEqual(measured["task"],changed["task"])
