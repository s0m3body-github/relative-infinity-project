"""A change in the field generator is observable even with the same material history."""
from math import tau
import unittest
import numpy as np
from . import pairing as p


class Pairing(unittest.TestCase):
    def test_spherical_transform(self):
        x,w = np.polynomial.legendre.leggauss(128)
        u = (1+x)/2
        w = w*u*u*(1-u*u)**3
        k = np.array([0.,.05,1.,2.,3.,5.,8.,12.,32.,64.,96.])
        np.testing.assert_allclose(p.transform(k),np.sinc(np.outer(k,u)/np.pi)@w/w.sum(),
                                   rtol=0.,atol=2.e-13)

    def test_equal_frequencies(self):
        q,counts,d,o,m = p.cube(11)
        x,y,z = np.mgrid[-11:12,-11:12,-11:12]
        r = (x*x+y*y+z*z).ravel()
        hist = np.bincount(r)[1:122]
        np.testing.assert_array_equal(q,np.flatnonzero(hist)+1)
        np.testing.assert_array_equal(counts,hist[hist!=0])
        np.testing.assert_allclose(2*d+3*o,2*counts,atol=1.e-12)
        i = list(q).index(9)
        # [300] and [221] first share a frequency at squared radius nine.
        self.assertEqual(counts[i],30)
        self.assertLess(m[i],np.sqrt(d[i]*o[i])-.01)
        np.testing.assert_allclose(m[:i],np.sqrt(d[:i]*o[:i]),atol=1.e-13)

    def test_rotated_tensor(self):
        a,b = p.angular(32),p.angular(64)
        np.testing.assert_allclose(a,b,rtol=0.,atol=1.e-12)
        np.testing.assert_allclose(b[:2],[.4,.4],rtol=0.,atol=1.e-13)
        self.assertLess(b[2],.4)
        spectrum = p.spectrum("space",32)
        row = p.compare(spectrum,16,128,"half")[0]
        self.assertLess(max(row["errors"].values()),1.e-10)
        self.assertLess(row["shell"]["peak"],1.e-12)
        self.assertGreater(row["orbit"]["peak"],1.e-6)
        self.assertLess(row["rest"],1.e-12)
        self.assertGreater(row["orbit"]["end"]*-1,1.e-6)

    def test_box_has_unequal_couplings(self):
        modes,mix = p.weights(p.spectrum("1",24),16)
        self.assertAlmostEqual(modes[0][0],tau**2)
        self.assertGreater(abs(modes[1].sum()-modes[2].sum()),.1)
        self.assertTrue(np.all(mix<=np.sqrt(modes[1]*modes[2])+1.e-12))
        row = p.compare(p.spectrum("1",32),16,128,"half")[0]
        self.assertGreater(row["rest"],1.e-8)
        self.assertLess(max(row["errors"].values()),1.e-10)
