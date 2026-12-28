import unittest

import numpy as np

from .quench import mechanism, fire, fit, read, robust


class SwitchTest(unittest.TestCase):
    def test_write_and_hold(self):
        x=np.zeros(16)
        x[0]=.001
        for sign,label in [(1,0),(-1,1),(0,-1)]:
            w=np.eye(16,dtype=np.int64)*sign*128
            z=fire(x,mechanism(w))
            self.assertEqual(read(z["energy"]),label)
            self.assertAlmostEqual(z["energy"]-1e-5,sign*1e-6/32)
            self.assertLess(z["defect"],1e-15)
            self.assertEqual(robust(x,w),label)
            if sign:
                self.assertGreater(z["change"],0.)
        with self.assertRaises(ValueError):
            mechanism(np.eye(16,dtype=np.int64)*4096)

    def test_rotation_and_symmetry(self):
        x=np.array([.0008,-.0003]*8)
        z=np.array([.0003,.0008]*8)
        w=np.diag(np.repeat(np.arange(1,9),2))
        self.assertAlmostEqual(fire(x,mechanism(w))["energy"],fire(z,mechanism(w))["energy"])
        w[0,1]=1
        with self.assertRaises(ValueError):
            mechanism(w)

    def test_training(self):
        x=np.zeros((4,16))
        x[0:2,0]=1
        x[2:4,1]=1
        m=fit(x,np.array([1.,1.,-1.,-1.]),"blocks")
        self.assertGreater(m[0,0],0)
        self.assertEqual(m[0,0],-m[1,1])
        self.assertEqual(m[1,0],0)
