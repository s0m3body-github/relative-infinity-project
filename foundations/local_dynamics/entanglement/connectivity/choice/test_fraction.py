import unittest
import numpy as np


class Fraction(unittest.TestCase):
    def test_known_local_and_joint_signal(self):
        from .fraction import basis, Q
        from ..shape import profile
        n=np.arange(2,15)
        h=basis(n,3,2)
        np.testing.assert_allclose(h[0],n-1)
        np.testing.assert_allclose(h[-1],n*np.cos(np.pi/(2*n)),atol=1.e-12)
        for q in (0.,.45,1.):
            i,=np.nonzero(Q==q)
            cost,v=profile(.92*h[i],h,np.eye(len(n)))
            self.assertAlmostEqual(Q[cost.argmin()],q)
            self.assertAlmostEqual(v[0,cost.argmin()],.92)

    def test_no_training_leak(self):
        from .fraction import run
        row=run("3","2","short","0","0")
        for r in row["measured"]["series"].values():
            self.assertLessEqual(max(r["training"]),5)
            self.assertGreaterEqual(min(r["testing"]),6)
            self.assertLessEqual(r["reference"]["visibility"],1.)
            self.assertIsNotNone(r["mixture"]["hold_rms"])
