import unittest
from . import returning as r


class Arrival(unittest.TestCase):
    def test_isolated(self):
        for i in range(4):
            self.assertIsNone(r.pick(i,3))
            self.assertGreater(r.pick(i,4)["words"],0)

    def test_overlap(self):
        path = ((1,"X"),(3,"X"),(4,"Y"))
        a,b,d = r.counts(3,path)
        self.assertEqual(b,160)
        self.assertGreaterEqual(a+d,b)
        self.assertAlmostEqual(r.dense(3,path,.001)[2],.998**d,places=11)

    def test_setting(self):
        out = r.responses()
        self.assertEqual(out["hits"],128)
        self.assertEqual(out["off"],0)
