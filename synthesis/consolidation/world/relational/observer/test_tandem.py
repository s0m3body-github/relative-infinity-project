"""Prediction and controls for information acquired from actual writers."""
from unittest import TestCase
import numpy as np
from . import tandem as t


class Tandem(TestCase):
    def test_equal_budgets_and_distinct_polarizations(self):
        a,b = (t.prepare(z)[0] for z in ("full","low"))
        for j in (0,1,2,4):
            np.testing.assert_array_equal(a[j],b[j])
        for scene in (a,b):
            self.assertAlmostEqual(t.world.totals(*scene)[1],119.)
        self.assertNotEqual(a[3][14,1],b[3][14,1])

    def test_drift_is_invisible_to_first_probe(self):
        a,b = (t.prepare(z)[0] for z in ("full","drift"))
        np.testing.assert_array_equal(a[3][:15],b[3][:15])
        self.assertNotEqual(a[3][-1,1],b[3][-1,1])

    def test_prepared_edges(self):
        for name in ("full","unseen","disconnect"):
            state,times = t.prepare(name)
            edges = state[-1].tolist()
            self.assertEqual([1,12,14,0] in edges,name!="unseen")
            self.assertEqual([0,14,0,0] in edges,name!="disconnect")
            self.assertIn([0,14,6,0],edges)
            self.assertLess(times[5],times[6])

    def test_reciprocal_probe(self):
        (x,p,m,z,e),_ = t.prepare("low")
        x[12] = x[14]+.37
        z[12,1] = .25j
        raw = np.column_stack((x,p,z)).ravel()
        dy = t.equations(0.,raw,m,e[e[:,0]!=1],e[e[:,0]==1]).reshape(-1,6)
        self.assertGreater(abs(dy[12,1]),.01)
        self.assertAlmostEqual(dy[12,1],-dy[14,1])
        old = z.copy()
        p0 = p.copy()
        t.world.step(x,p,m,z,e,1.e-7)
        np.testing.assert_allclose((z-old)/1.e-7,dy[:,2:],atol=2.e-6)
        np.testing.assert_allclose((p-p0)/1.e-7,dy[:,1],atol=2.e-6)
