"""One root and one field clock for the complete comparison."""
import unittest
import numpy as np
from . import combined as m


class Combined(unittest.TestCase):
    def test_choice(self):
        self.assertEqual(len([v for v in m.directions.roots() if v["admissible"]]),1)
        self.assertLess(abs(m.directions.moments(m.ALPHA)["angular"]),1.e-12)
        self.assertAlmostEqual(m.SIGMA**2,40*(m.ALPHA+1/24)/3,places=14)
        for i in range(3):
            z = m.instrument.crosscheck(i,m.ALPHA)
            self.assertLess(max(z["factor"],z["wave"]),1.e-12)
            self.assertGreater(z["omitted"],.01)

    def test_partial_ticks(self):
        for step in (2,1/m.SIGMA):
            w = m.release.cycle_weights(64,step)
            self.assertLess(np.max(abs(w.sum(axis=1)-1)),1.e-13)
            self.assertLess(np.max(abs(w.sum(axis=0)[:-1]-8/(64*step))),1.e-13)
            self.assertTrue(np.all(w>=0))

    def test_release(self):
        v = m.tensor.run_tensor(32,16,"shear",1/m.SIGMA,m.ALPHA)
        self.assertLess(v["path_error"],1.e-10)
        self.assertLess(v["constraint"],1.e-10)
