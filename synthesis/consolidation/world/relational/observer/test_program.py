import unittest
import numpy as np
from . import program as p


class Program(unittest.TestCase):
    def test_scanner(self):
        for r in (0,1,7,128,349,352):
            stored = p.isolated(p.c.GS[r])
            self.assertTrue(np.allclose(stored,p.ORIENT[r],atol=1.e-12))

    def test_no_rank_at_stop(self):
        counts = p.advance(36)
        for r in (0,19,352):
            phases = p.read(p.isolated(p.c.GS[r]),counts)
            v = p.target(np.sin(phases)**2)
            self.assertEqual(int(v[0]),1)
            self.assertEqual(int(v[35]),0)
            self.assertEqual(int(v[36]),int(r>=19))

    def test_saturated(self):
        self.assertAlmostEqual(p.target(np.array([[1.,0.],[1.,1.]]))[0],0.)
        self.assertAlmostEqual(p.target(np.array([[1.,0.],[1.,1.]]))[1],1.)
