import unittest
import numpy as np
from . import lanes as l


class Lanes(unittest.TestCase):
    def test_station_geometry(self):
        state = l.inputs(l.c.GS[0])
        x,p,m,z,e = state
        self.assertEqual(len(x),3*352)
        self.assertEqual(len(e),2*352)
        self.assertTrue(np.all(x[1::3]==0.))
        self.assertTrue(np.all(p[2::3]==1.))

    def test_no_contact(self):
        x,p,m,z,e = l.inputs(l.c.GS[0])
        received = l.deliver(np.column_stack((x,p,z))[1::3])
        self.assertEqual(received["hits"],0)
        self.assertTrue(np.all(received["pairs"][:,0]==1.))

    def test_swap(self):
        pairs = np.array([[j%2,(j+1)%2] for j in range(9)])
        out = l.targets(pairs,0)
        np.testing.assert_allclose(out["speeds"],-.5*pairs[:,1],atol=1.e-6)
