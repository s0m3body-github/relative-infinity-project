"""Independent inputs and refusal to convert a nonreturn into escape."""
import unittest
import numpy as np
from . import excursion_limit as q


class Limit(unittest.TestCase):
    def test_isolated(self):
        p = q.isolated(20,96)
        self.assertAlmostEqual(p["H"],p["tail"],delta=1.e-6)
        self.assertAlmostEqual(p["M"],p["E"],delta=1.e-7)
        self.assertTrue(0<p["ring"]<p["line"]<p["infinity"])
        for d in (22,24,28):
            r = q.isolated(d,192)
            self.assertAlmostEqual(r["infinity"]/p["infinity"],np.exp(-(d-20)/8),10)

    def test_return_after_cut(self):
        self.assertEqual(q.classify(90,150,100),"radius")
        self.assertEqual(q.classify(90,150,200),"radius")
        self.assertEqual(q.classify(None,150,100),"unresolved")
        self.assertEqual(q.classify(None,150,200),"return")
        self.assertEqual(q.classify(110,90,200),"return")

    def test_interval(self):
        self.assertEqual(q.bracket([(1.,"return"),(2.,"radius")]),[1.,2.])
        self.assertIsNone(q.bracket([(1.,"return"),(2.,"unresolved"),(3.,"radius")]))
        self.assertIsNone(q.bracket([(1.,"radius"),(2.,"return")]))
        self.assertIsNone(q.bracket([(1.,"return"),(2.,"return")]))

    def test_masses(self):
        q0 = q.isolated(20,192)
        self.assertGreater(q0["trip"],0.)
        self.assertGreater(q0["line"],q.isolated(28,192)["line"])
