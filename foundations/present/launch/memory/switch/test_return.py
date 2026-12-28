import unittest

import numpy as np

from .crossing import E0, along, timed
from .temporary import Sections, train, response


class ReturnTest(unittest.TestCase):
    def setUp(self):
        self.x=np.arange(1,49,dtype=float).reshape(3,16)
        self.a=np.array([np.diag(np.arange(1,9))*.01]*4)

    def test_return_and_slope(self):
        drive=Sections(self.a)
        free=.5*np.sum(self.x**2,axis=1)
        for i in range(5):
            dx,f=drive.forces(self.x,i/4)
            np.testing.assert_array_equal(drive.potential(self.x,i/4),free)
            np.testing.assert_array_equal(f,np.zeros_like(f))
            np.testing.assert_allclose(dx[:,::2],self.x[:,1::2]*np.arange(1,9)/4)
        g,f=drive.forces(self.x,.09)
        eps=1.e-6
        v=(drive.potential(self.x,.09-eps)-drive.potential(self.x,.09+eps))/(2*eps)
        np.testing.assert_allclose(f[:,0],v,atol=2.e-5)

    def test_free_response(self):
        predicted=response(self.x,self.a,4.)
        a=along(self.x,Sections(self.a*1.e-4),4.,512)
        b=along(self.x,Sections(-self.a*1.e-4),4.,512)
        np.testing.assert_allclose((a.work-b.work)/2.e-4,predicted,atol=.001)
        self.assertGreater(max(abs(predicted)),10)

    def test_transfer(self):
        drive=Sections(self.a)
        a=along(self.x,drive,4.,512)
        b=timed(self.x,drive,4.,512)
        np.testing.assert_allclose(a.work,b.work,atol=.001,rtol=0.)
        np.testing.assert_allclose(b.time,a.time,atol=1.e-7,rtol=0.)
        self.assertLess(max(abs(b.defect)),.001)
        self.assertLess(max(abs(b.work)),E0)
        self.assertGreater(np.linalg.norm(b.state-self.x),1.)

    def test_calibration(self):
        w=train(self.x,np.array([1.,-1.,1.]),4,4.)
        np.testing.assert_array_equal(w,w.transpose(0,2,1))
        self.assertAlmostEqual(np.linalg.norm(w),.125,places=4)
        with self.assertRaises(ValueError):
            Sections(10*w)
