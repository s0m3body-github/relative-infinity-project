from fractions import Fraction as F
import unittest

from .body import Life
from ..actuator.budget import Case


class LifeTest(unittest.TestCase):
    def test_motionless(self):
        for loop in (0,1):
            previous = Case(6,1,loop)
            life = Life((8,8,6,7),1,loop)
            for z in ((1,3),(8,8),(7,1),(4,6)):
                old = previous.row(z,3)
                for mode in ("signed","live"):
                    record = life.read(z,3,"IO",mode)
                    self.assertEqual(record[:5],old["active" if mode=="signed" else "available"])
                self.assertEqual(old["skip"][0],life.read(z,3,"","signed")[0])

    def test_obstruction(self):
        c = Life((8,0,8,7),0,0)
        for z in ((8,8),(4,4)):
            v = c.read(z,3,"IO","signed")
            self.assertEqual(v[0],v[1]/2)
            self.assertEqual(v[4],0)
        self.assertGreater(c.read((8,8),1,"B","signed")[0],c.read((8,8),1,"","signed")[0])

    def test_extra_power(self):
        life = Life((7,6,8,7),0,0)
        blind = life.read((8,8),3,"","signed")[0]
        self.assertEqual(life.read((8,8),3,"IO","signed",0)[0],
                         blind*(1+F(7,8)**3*F(6,8)**2))
