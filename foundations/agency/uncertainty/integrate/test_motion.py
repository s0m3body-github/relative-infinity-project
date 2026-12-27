from unittest import TestCase
from math import pi
from . import motion as m


class Scatter(TestCase):
    def test_return(self):
        for key in (43,18):
            for hit in ("0","1"):
                x,v = m.start(key,hit)
                row = m.ends(x,v,False,False)
                self.assertAlmostEqual(row["fidelity"],1.)
                self.assertAlmostEqual(row["negative"],.5*int(hit))
                self.assertLess(m.ends(x,v,True,False)["negative"],1e-10)

    def test_phase(self):
        for t in (0.,.04,pi/2):
            self.assertLess(m.scatter_check(t),1e-11)
