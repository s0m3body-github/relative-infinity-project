"""Momentum histories and camera normalization."""
import unittest
import numpy as np
from . import paths as p


class Return(unittest.TestCase):
    def test_each_gate_and_momentum(self):
        for n in p.ORDERS:
            for d in (.0003,.001,.003):
                steps = p.schedule(n,d)
                self.assertEqual(len(steps),2*n-1)
                self.assertEqual(sum(r[2] for r in steps),2*n-2)
                for fast in (False,True):
                    for port in (0,1):
                        j,hits,x = 0,0,0.
                        for i,(t,l,area,arm) in enumerate(steps):
                            if i==0:
                                y = int(fast)
                            elif i==len(steps)-1:
                                y = port
                            elif j in (l,l+1):
                                self.assertTrue(arm==2 or bool(arm)==fast)
                                y = 2*l+1-j
                                hits += 1
                            else:
                                y = j
                            x += (y-j)*p.R*(p.READ-t)
                            j = y
                        self.assertEqual(hits,n-1)
                        self.assertAlmostEqual(x-p.origin(n,d),port*6.,places=8)

    def test_recapture_and_ideal_paths(self):
        v = np.zeros(8192)
        rng = np.random.default_rng(77)
        on = p.track(rng,4,.001,v,np.full_like(v,.5),np.ones_like(v))
        self.assertTrue(on["ok"].all())
        self.assertLess(float(np.max(np.minimum(abs(on["z"]),abs(on["z"]-6)))),1.e-9)
        off = p.track(rng,4,.001,v,np.full_like(v,.5),np.full_like(v,.75))
        self.assertGreater(sum((~off["ok"]) & (np.minimum(abs(off["z"]),abs(off["z"]-6))<1)),0)
        self.assertLess(abs(off["ok"].mean()-.75**3),.03)
        self.assertLess(float(np.max(abs(off["kick"]))),p.R)

    def test_first_photon_and_image(self):
        for n in p.ORDERS:
            a = np.array([s[2] for s in p.schedule(n,.001)])
            for life in p.LIFE:
                f = p.scatter(np.cumsum(a)-a,a,n,life)
                self.assertAlmostEqual(float(f@a/a.sum()),1-np.exp(-(n-1)/life))
        z = np.linspace(-12,18,161)
        for w,b in p.CUTS:
            left,right = p.camera(z,w,b)
            np.testing.assert_allclose(left,right[::-1],atol=1.e-12)
            self.assertLessEqual(max(left+right),1+1.e-12)

    def test_analyzer(self):
        a,b = p.camera(np.array([0.,6.]),1.,.1)
        self.assertAlmostEqual(float(a[0]-b[0]),1.)
        self.assertAlmostEqual(float(b[1]-a[1]),1.)
        self.assertAlmostEqual(float(a.sum()+b.sum()),2.)
