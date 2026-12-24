"""Prescribed motion, exact early lags and an independent frequency calculation."""
import unittest
from fractions import Fraction
import numpy as np
from . import smooth as d


class Drives(unittest.TestCase):
    def test_histories(self):
        for step in d.s.c.TIMES:
            for tag,f in d.profiles(64,step).items():
                self.assertEqual(f[0],0.)
                self.assertEqual(f[-1],0.)
                self.assertGreater(f.max(),0.)
                self.assertLessEqual(f.max(),1.+1.e-14)
                if tag!="spike":
                    self.assertLess(abs((len(f)-1)/(64*d.s.c.TIMES[step])-1/int(tag)),
                                    1/(64*d.s.c.TIMES[step]))

    def test_contact_and_reflection(self):
        f = np.array([0.,1.,0.])
        P = np.array([[0.,6.,1.,2.,3.],[0.,3.,5.,4.,1.]])
        w,c = d.convolve(f,P)
        np.testing.assert_array_equal(w,[3.,1.5])
        np.testing.assert_array_equal(c,[1.,5.])
        for shape in d.profiles(64,"clock").values():
            p = np.random.default_rng(42).normal(size=(2,2*len(shape)))
            p[:,0] = 0.
            ref = d.convolve(shape,p)
            for tilt in (1,-1):
                e = np.array([1.,tilt])/np.sqrt(2.)
                totals = []
                for sign in (1,-1):
                    q = np.outer(np.r_[shape[:-1],sign*shape],e)
                    a = np.roll(q,1,axis=0)-2*q+np.roll(q,-1,axis=0)
                    g = a*[30.,20.]+q*[5.,9.]
                    for i in range(2):
                        g[:,i] -= np.convolve(p[i],q[:,i])[:len(q)]
                    totals.append(np.sum(q[:,0]*g[:,1]-q[:,1]*g[:,0]))
                self.assertAlmostEqual(totals[0]-totals[1],tilt*(ref[1][0]-ref[1][1]))

    def test_direct_and_frequency(self):
        for n,step in ((32,"clock"),(48,"half"),(32,"quarter")):
            z = d.run(f"{n}-{step}")
            self.assertLess(max(z["errors"].values()),1.e-10)
            self.assertTrue(z["strict"])
            for row in z["rows"].values():
                for v in row.values():
                    self.assertGreater(min(v[:2]),0.)
                    self.assertLess(abs(v[3]),1.e-10)

    def test_body_diagonal(self):
        # (1,-1,0) / sqrt(2), (1,1,-2) / sqrt(6) span the [111] plane.
        # Diagonals of X and Y have the following rational numerators.
        x,y = (1,1,-2),(1,-1,0)
        self.assertEqual(sum(a*b for a,b in zip(x,y)),0)
        self.assertEqual(Fraction(sum(i*i for i in x),18),Fraction(1,3))
        self.assertEqual(Fraction(sum(i*i for i in y),6),Fraction(1,3))
        np.testing.assert_allclose(d.s.l.tensors("body")[1],[1/3,1/3],rtol=0.,atol=1.e-15)
