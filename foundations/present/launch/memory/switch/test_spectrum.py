import unittest

import numpy as np

from .crossing import along, timed
from .spectrum import Profile, traceless, recover, design


class SpectrumTest(unittest.TestCase):
    def test_complete_space(self):
        # One symmetric basis element per independent matrix entry.
        for j in range(16):
            for k in range(j,16):
                a=np.zeros((16,16))
                a[j,k]=a[k,j]=.01
                b=traceless(a)
                path=Profile(b)
                np.testing.assert_allclose(recover(path),b,atol=2.e-15)
                for u in (0.,1.):
                    p,d=path.profile(u)
                    self.assertLess(np.max(abs(p)),1.e-14)
                    self.assertLess(np.max(abs(d)),1.e-14)

    def test_direction(self):
        a=np.arange(256).reshape(16,16)
        t=traceless((a+a.T)/20000)
        rev=(-1)**np.arange(16)
        np.testing.assert_allclose(recover(Profile(t,back=True)),-rev[:,None]*t*rev,atol=1.e-13)
        self.assertTrue(np.all(traceless(np.eye(16))==0))
        with self.assertRaises(ValueError):
            Profile(np.eye(16))

    def test_nonzero_transit(self):
        v=np.arange(1,65,dtype=float).reshape(4,16)
        t=design(v,np.array([1.,-1.,1.,-1.]))
        p=Profile(.1*t)
        a=along(v,p,8*np.pi,2048)
        b=timed(v,p,8*np.pi,2048)
        self.assertLess(np.max(abs(a.work-b.work)),.001)
        self.assertGreater(np.max(abs(b.work)),1.)
        self.assertLess(max(abs(b.defect)),.001)
