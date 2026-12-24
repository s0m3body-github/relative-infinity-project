"""Direct interior transfers must stay inside the analytic bounds."""
import unittest
import numpy as np
from .. import device
from . import link,ceiling as c


class Envelope(unittest.TestCase):
    def test_limit(self):
        for k,rho in zip(link.LINKS,device.links("optical")):
            np.testing.assert_allclose(c.state(k,15.,"count","archive"),rho,atol=1.e-12)
            ideal = c.state(k,15.,"count","upper")
            self.assertAlmostEqual(ideal[1,2]**2,ideal[1,1]*ideal[2,2])
            self.assertTrue(np.all(ideal.diagonal()==c.state(k,15.,"count","perfect").diagonal()))
            self.assertLessEqual(link.factor(ideal,link.target(k,15.,True)[0]),1.)

    def test_interior(self):
        states = [c.state(k,10.,"count","perfect") for k in link.LINKS]
        cells = c.vertices(states,[0.,0.],"matched","accepted")
        test = device.source_corners(tuple(link.phase(r,s) for r,s in zip(states,(.37,.64))),
                                     "average","accepted",link.history("redistribute"))[0]
        for kind,sample in (("equal",test.mean(axis=(0,1))),
                            ("free",.33*test[0,1]+.67*test[1,2])):
            bounds = c.limits(cells,10.,kind)
            for name,v in device.observables(sample).items():
                if name not in ("pooled","unconditional"):
                    continue
                for axis,value in zip(device.PANEL,v):
                    lo,hi = bounds[name+"/"+axis]["bounds"]
                    self.assertLessEqual(lo-1.e-12,value)
                    self.assertGreaterEqual(hi+1.e-12,value)

    def test_single_corner(self):
        states = list(device.links("optical"))
        cells = c.vertices(states,[1.,1.],"matched","accepted")
        bounds = c.limits(cells,15.,"equal")
        self.assertAlmostEqual(bounds["pooled/X"]["bounds"][1],.7194792228284,places=11)
        self.assertAlmostEqual(bounds["outcomes/01"]["bounds"][0],.6773271661486556,places=11)
