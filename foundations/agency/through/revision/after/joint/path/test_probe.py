import unittest
from . import probe as p


class Probe(unittest.TestCase):
    def test_blind(self):
        for mode in p.c.MODES:
            z=p.compare(.821,mode)
            for op in ("keep","flip","reset"):
                self.assertLess(z[op]["spare"],1e-10)
            for op in ("keep","flip","reset","X","Z"):
                self.assertLess(z[op]["pair"],1e-10)
            self.assertGreater(z["X"]["spare"],.01)
            self.assertGreater(z["exchange"]["pair"],.01)
            self.assertGreater(z["turn"]["pair"],.01)

    def test_old(self):
        row=p.compare(.821,"source")
        self.assertAlmostEqual(row["flip"]["direct"],.049296419817152215)
        self.assertGreater(row["keep"]["classical"],.01)

    def test_reset(self):
        self.assertAlmostEqual(sum(p.pair("reset")),1.)
        self.assertTrue(all(abs(v-.25)<1e-10 for v in p.pair("reset")))
