import unittest
from . import optics as o


class Optics(unittest.TestCase):
    def test_transcription(self):
        self.assertEqual(len(o.DATA),21)
        self.assertEqual(sum(r["S"] is not None for r in o.DATA.values()),9)
        self.assertEqual(sum(r["W"] is not None for r in o.DATA.values()),16)
        self.assertEqual(o.DATA["X-Z-"]["dW"],.02)

    def test_preparations(self):
        for path in o.DATA:
            s,w=o.ideal(path)
            fit=o.model(path)
            self.assertAlmostEqual(s,fit["S"],delta=.0003)
            self.assertAlmostEqual(w,fit["W"],delta=.0003)
        self.assertLess(o.model("X-Z-",relative=False)["S"],2.)
        self.assertLess(o.model("start",True)["S"],o.ideal("start")[0])

    def test_common_history(self):
        for z in ("Z+","Z-","X+","X-"):
            self.assertGreater(o.model(z+"Z-")["S"],o.model(z)["S"])
            self.assertLess(o.model(z+"Z-")["prob"],o.model(z+"Z+")["prob"])
