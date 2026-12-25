import unittest
import numpy as np
from . import stream as s


class Stream(unittest.TestCase):
    def test_inverse(self):
        z,m=s.prepare(3,1,128,16)
        q=z.copy()
        for order in (0,1):
            s.evolve(z,m,128,4,order,1/3)
            s.evolve(z,m,128,-4,order,1/3)
            np.testing.assert_allclose(z,q,atol=5.e-14,rtol=0.)

    def test_power_and_conjugate(self):
        row=s.run("p_4_a128")
        other=s.run("p_9_a128")
        np.testing.assert_allclose(row["X"],other["X"],atol=5.e-13,rtol=0.)
        self.assertLess(row["drift"],1.e-10)
        self.assertGreater(max(abs(np.array(row["y"])-other["y"])),1.e-6)

    def test_extrapolation(self):
        self.assertAlmostEqual(s.limit(np.array([.25]),np.array([.0625]))[0],0.,14)

    def test_labels(self):
        # equality at twice tolerance permits a shared label
        x=np.array([[0.,0.],[0.,1.],[0.,2.]])
        self.assertEqual(s.labels(x,.5),2)
        self.assertEqual(s.labels(x,.49),3)
        self.assertEqual(s.labels(x,1.),1)
        self.assertEqual(s.labels(x,.5,[[0],[1],[2]]),1)
