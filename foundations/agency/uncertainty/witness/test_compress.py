import unittest

from . import compress as c


class Delivery(unittest.TestCase):
    def test_limit(self):
        for kind,index,expected in (("uniform",0,0.),("pair",10,1.)):
            row = c.evolve(kind,index,False)
            for x in row["initial"]+row["final"]:
                self.assertAlmostEqual(x,expected,places=11)
            self.assertFalse(row["flags"])

    def test_weak(self):
        row = c.evolve("uniform",6,True)
        self.assertAlmostEqual(row["initial"][0],.639349722,places=8)
        self.assertAlmostEqual(row["final"][0],.641909624,places=8)
        self.assertLess(row["residual"],1e-10)

    def test_dimension(self):
        sizes = c.span()
        self.assertEqual(sizes[:2],[1,4])
        self.assertEqual(sizes[-1],256)
        self.assertEqual(sorted(sizes),sizes)
