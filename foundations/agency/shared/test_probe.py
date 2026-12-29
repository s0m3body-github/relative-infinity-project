from collections import Counter
import unittest

from .arms import majority
from .probe import masks, identify, correct, probe, corruptions, fault_schedule


class Probe(unittest.TestCase):
    def test_exact_balance_only(self):
        for n in (2,4,6,8):
            for mask in range(1<<n):
                outputs = {majority(n,j)(mask) for j in range(n)}
                self.assertEqual(len(outputs)==2,mask.bit_count()*2==n)

    def test_fresh_and_reused(self):
        n = 6
        schedule = masks(n)
        self.assertEqual(len(schedule),3)
        for omit in range(n):
            history = Counter()
            for word in range(8):
                gate = majority(n,omit)
                obs = probe(n,gate,schedule,word,1)
                self.assertEqual(identify(n,schedule,obs["reference"]),omit)
                self.assertEqual(obs["reference"],obs["reused"])
                history[obs["registers"]] += 1
            self.assertEqual(history,Counter(range(8)))

    def test_action(self):
        self.assertEqual(correct(0,3,1),1)
        self.assertEqual(correct(3,3,1),0)

    def test_adverse_error(self):
        codes = fault_schedule()
        corrected = set()
        for code in codes:
            hood = set(corruptions(code,5))
            self.assertEqual(len(hood),6)
            self.assertTrue(corrected.isdisjoint(hood))
            corrected.update(hood)
        self.assertLess(len({y for x in codes for y in corruptions(x&15,4)}),20)
