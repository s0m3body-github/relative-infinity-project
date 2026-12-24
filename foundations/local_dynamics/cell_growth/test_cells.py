"""Exact controls before interpreting any dimension or hidden connection."""
import unittest
import numpy as np
from scipy.sparse.csgraph import connected_components
from . import mesh

class CellTests(unittest.TestCase):
    def test_growth(self):
        for cap in (4,5,6,7,8,10):
            for rule in mesh.RULES:
                a,h=mesh.split(300,cap,rule,1)
                self.assertEqual(len(h),296)
                self.assertEqual(connected_components(a)[0],1)
                self.assertFalse(a.diagonal().any())
                self.assertLessEqual(max(a.sum(axis=1).A1),cap)
                self.assertEqual((a!=a.T).nnz,0)
                if rule=="divide":
                    self.assertEqual(a.nnz//2,300)

    def test_torus(self):
        for d in (2,3,4):
            a=mesh.torus(10,d)
            self.assertTrue(np.all(a.sum(axis=1).A1==2*d))
            row=mesh.distances(a,[0])[0]
            self.assertEqual(sum(row==2),2*d*d)
            self.assertEqual(max(row),5*d)

    def test_field_and_front(self):
        a=mesh.torus(16,2)
        b=mesh.overlay(a,[(0,136)])
        self.assertEqual(mesh.distances(a,[0])[0,136],16)
        self.assertEqual(mesh.distances(b,[0])[0,136],1)
        result=mesh.probe(a,[0,51],5)
        self.assertLess(result["mass_error"],1e-10)
        self.assertLess(result["gauss_error"],1e-10)
        self.assertAlmostEqual(result["return"]["1"],.6)
        self.assertEqual(result["balls"]["2"],13.)
        self.assertGreater(result["potential_drop"]["1"],0.)

    def test_contact_budget(self):
        a,h=mesh.split(1024,6,"share",17)
        ends,other=mesh.pairs(a,h,8)
        self.assertEqual(len(ends),len(other))
        self.assertEqual(len(set(sum((list(e) for e in ends),[]))),2*len(ends))
        b=mesh.overlay(a,ends)
        self.assertLessEqual(max(b.sum(axis=1).A1),7)
        self.assertEqual(b.nnz-a.nnz,2*len(ends))

    def test_saturation(self):
        self.assertIsNone(mesh.power(15,100,100))
        self.assertAlmostEqual(mesh.power(4,32,100),3.)
