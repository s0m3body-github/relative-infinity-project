from unittest import TestCase
from . import marker as m


class Marker(TestCase):
    def test_bounds(self):
        for h in (32,128,1024):
            for r in (4,16,64):
                q = m.plan(h,r)
                self.assertGreaterEqual(4**q.length,256*r*h)
                self.assertLess(4**(q.length-1),256*r*h)
                self.assertLessEqual(q.low,q.bits)
                self.assertLess(1<<(q.bits-1),q.slots*r)
                self.assertGreaterEqual(1<<q.bits,q.slots*r)

    def test_overlaps(self):
        words = m.code(m.plan(64,16))
        self.assertTrue(m.separated(words))
        self.assertFalse(m.separated([words[0],words[0]]))
        self.assertFalse(m.separated([(3,1,3)]))

    def test_attack(self):
        for kind in ("arms","through"):
            row = m.trial(kind,32,16)
            self.assertFalse(row["flags"])
            self.assertEqual(row["mistakes"],row["slots"])
            self.assertEqual(row["fewer"],row["slots"])
            self.assertEqual(row["short_flight"],0)

    def test_1024(self):
        plan = m.plan(1024,16)
        self.assertEqual((plan.length,plan.slots,plan.low,plan.bits),(11,85,11,11))
