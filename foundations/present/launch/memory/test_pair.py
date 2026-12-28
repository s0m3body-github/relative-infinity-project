import unittest

import numpy as np

from .pair_read import radii, budget, observe, minima, projection


class ReferenceTest(unittest.TestCase):
    def test_exact_common_changes(self):
        z=np.arange(1,9)+1j*np.arange(10,18)
        w=np.exp(1j*np.arange(8)*1.234)
        self.assertLess(np.max(abs(projection(z*w,64*w)-z)),1e-12)
        with self.assertRaises(ValueError):
            projection(z,0*w)

    def test_rounded_read_and_mismatch(self):
        z=np.array([.0008,-.0003]*8)
        x=1e5*(z[::2]+1j*z[1::2])
        y,w=observe(z,False)
        self.assertLess(np.linalg.norm(y-x)*100,budget(np.rint(z*1e7).astype(np.int64),8,64))
        self.assertGreater(np.linalg.norm(w-x),10.)
        self.assertGreater(np.linalg.norm(observe(z,True)[0]-x),10.)

    def test_banks(self):
        x=np.array([3,4,0,5])
        bank=np.array([[0,5,0,5],[2,4,0,-5]])
        self.assertEqual(radii(bank).tolist(),[[5,5],[4,5]])
        self.assertEqual(minima(x,bank,True).tolist(),[0,1,10])
        self.assertEqual(budget(x,0,64),208)
        self.assertLess(budget(x,1,256),budget(x*500,1,16))
