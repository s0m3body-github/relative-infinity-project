import unittest
from . import field as f


class Field(unittest.TestCase):
    def test_tail(self):
        for mu in (0.,.01,.5,2.,5.):
            self.assertLess(f.fock(mu)["error"],1e-12)

    def test_parity(self):
        for n in range(1,6):
            w=f.weights(n,.13)
            self.assertAlmostEqual(w["distance"],(.52*.87)**(n/2))
            self.assertLess(f.direct(n,.13),1e-10)
            self.assertGreaterEqual(w["penalty"]+1e-12,w["distance"]**2)
            self.assertLessEqual(w["penalty"],w["distance"]+1e-12)

    def test_limits(self):
        for n in (1,2,5,8):
            self.assertEqual(f.weights(n,0.)["penalty"],0.)
            self.assertAlmostEqual(f.weights(n,.5)["penalty"],1.)
        self.assertGreater(f.weights(2,.01)["penalty"],f.weights(2,.01)["distance"]**2)
