"""Predictions and a counterexample for the two-component contact construction."""
import unittest
import numpy as np
from . import exchange as m


class ReturnTests(unittest.TestCase):
    def test_one_way_and_rest(self):
        for weight in (0.,.1,.5,.75,1.):
            plane = np.array([[1.,0.],[0.,1.]],complex)
            w = np.array([weight,1-weight])
            g = m.generator(plane,w)
            self.assertAlmostEqual(m.frequency(g),2*np.sqrt(weight*(1-weight)))
            self.assertAlmostEqual(m.drift(plane,w)[2],2*weight-1)
            np.testing.assert_allclose(g+g.T,0.,atol=1.e-14)
        self.assertEqual(m.frequency(m.generator(np.array([[1.,0.],[1j,0.]]),[.5,.5])),0)

    def test_more_than_two_ports(self):
        for n in (3,7,17):
            u,p = m.ports(n,386+n)
            v = m.drift(u,p)
            G = m.generator(u,p)
            self.assertAlmostEqual(m.frequency(G)**2,1-v@v)
            self.assertEqual(np.linalg.matrix_rank(G,tol=1.e-10),4)
            self.assertLess(np.linalg.norm(G@G@G+(1-v@v)*G),1.e-11)

    def test_routing_at_identical_drift(self):
        r = m.swap()
        self.assertAlmostEqual(r["fixed"],-1)
        self.assertAlmostEqual(r["changed"],-24/25)
        self.assertAlmostEqual(r["carried"],-1)
        self.assertLess(r["drift"],1.e-13)
        self.assertAlmostEqual(r["untouched"],1-(24/25)**2)
        self.assertLess(r["norm_error"],1.e-13)

    def test_physical_partition_and_duplicate_port(self):
        u,p = m.ports(5,738)
        self.assertLess(m.split_error(u,p),1.e-12)
        # Two independent unidirectional processes remain two stationary records.
        z = np.eye(2,dtype=complex)
        self.assertEqual(m.frequency(m.generator(z,[.5,.5],coupled=False)),0)
        self.assertAlmostEqual(m.frequency(m.generator(z,[.5,.5])),1)

    def test_independent_axes(self):
        u = np.eye(3)
        self.assertEqual(m.area(u,[1,0,0]),0)
        self.assertEqual(m.area(u,[1,1,0]),1)
        self.assertEqual(m.area(u,[1,-1,0]),-1)
        self.assertEqual(m.area(np.array([u[0],-u[0]]),[1,1]),0)
