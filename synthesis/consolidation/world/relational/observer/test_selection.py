import unittest

from . import selection as s


class Choice(unittest.TestCase):
    def test_transport(self):
        for r in (0,127,310,352):
            w = float(s.c.GS[r])
            self.assertAlmostEqual(s.signal(w),2*w/9,places=14)

    def test_alias(self):
        # Both distances cross the 0.25 cut. The wrong row replaces the true row.
        case = s.adverse()
        a,b = case["pair"]
        self.assertEqual(case["patterns"],[[a],[b]])

    def test_timing(self):
        self.assertEqual(s.match(352,1.).tolist(),[352])
        self.assertEqual(s.match(352,s.renew.given(100)).tolist(),[352])
