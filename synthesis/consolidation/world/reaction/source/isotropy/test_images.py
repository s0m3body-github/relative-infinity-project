"""High-frequency and contact checks for the finite-volume pulse certificate."""
from fractions import Fraction as F
import unittest
import numpy as np
from . import images as i


class Images(unittest.TestCase):
    def test_strip(self):
        for model in ("old","full","mean"):
            u = F(3,2)
            v,z = i.strip(i.wave(model),u)
            for x,y,a in ((.1,.3,.2),(1.2,0.,.9),(np.pi,1.3,1.5)):
                k = np.array([x,y,a])
                p = 4*np.sin(k/2)**2
                def evaluate(poly):
                    return sum(float(b)*np.prod(p**r) for r,b in poly.items())
                q = 4*np.sin((k+[1j*np.log(float(u)),0.,0.])/2)**2
                value = sum(q[h]*i.m.filter_axis(model,*np.roll(q,-h))**2 for h in range(3))
                self.assertLess(abs(value-evaluate(v)-1j*np.sin(x)*evaluate(z)),1.e-12)

    def test_low(self):
        # The exact nearest-neighbour impulse has no support beyond j-1.
        for j in (1,9,65):
            self.assertLess(i.image_error(j,240,12,F(3,2),F(6,5)),F(1,10**24))
        self.assertGreater(i.image_error(20,25,24,F(3,2),F(6,5)),1)

    def test_edges(self):
        for model in ("old","full","mean"):
            a = i.wave(model)
            self.assertEqual(a.get((0,0,0),0),0)
            for k in range(3):
                self.assertEqual(a[tuple(int(j==k) for j in range(3))],1)
            v,z = i.strip(a,F(1))
            self.assertEqual(v,a)
            self.assertEqual(z,{})
