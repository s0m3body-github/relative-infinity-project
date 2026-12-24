import unittest
import numpy as np
from . import axes as a


class Directions(unittest.TestCase):
    def test_axis(self):
        for name in a.WORDS:
            for n in (1,4):
                for m,k in ((0.,.4),(.2,0.),(.12,.25)):
                    q=a.spectrum(name,n,m,np.array([[k,0.,0.]]))
                    if not k or not m:np.testing.assert_allclose(q,np.hypot(m,k),atol=1.e-13)
                    if name=="ordered":
                        np.testing.assert_allclose(q,n*np.arccos(np.cos(m/n)*np.cos(k/n)),atol=1.e-12)
                self.assertGreater(a.corner(name,0.),0.)

    def test_rotation(self):
        p=np.array([[.4,0.,0.],[.24,.32,0.]])
        for name in a.WORDS:
            q=a.spectrum(name,1,0.,p)
            self.assertLess(float(q[1].mean()),.4)
            self.assertLess(abs(a.spectrum(name,4,0.,p)[1].mean()-.4),abs(q[1].mean()-.4))

    def test_relabeling(self):
        self.assertAlmostEqual(a.collision(.1,0.)["energy"],0.)
        event=a.collision(.1,.6)
        self.assertGreater(event["energy"],0.)
        self.assertLess(abs(event["pseudo_energy"]),1.e-14)
        with self.assertRaises(ValueError):a.reduce([])
