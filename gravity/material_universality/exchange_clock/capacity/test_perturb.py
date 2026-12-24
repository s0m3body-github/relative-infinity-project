import unittest

import numpy as np
from . import ledger as m, perturb as p


class Perturbation(unittest.TestCase):
    def test_budget(self):
        for bits in (16,24,28,32):
            a,b = p.words(bits)
            np.testing.assert_array_equal(a[:-1]+b[:-1],bits+4)
            self.assertTrue((a>=4).all() and (b>=4).all())

    def test_independent_laws(self):
        for kind in ("coin","scalar"):
            for depth in (6,18):
                z = p.trace(128,.15,2.**-depth,"phase",24,.31,kind,reverse=True)
                self.assertLess(z["gauge"],1.e-12)
                old = m.trace(128,.15,2.**-depth,"phase",24,.31,kind)["values"]
                r = z["values"]
                for key in ("first","motion","moving_lift","fall","lift"):
                    self.assertAlmostEqual(r[key][0],old[key][0],delta=1.e-7)
                self.assertEqual(r["wraps"][-1],0.)
                self.assertGreater(r["fall"][-1],0.)
                self.assertAlmostEqual(r["lift"][-1],1.,delta=.001)
        with self.assertRaises(ValueError):
            m.reduce([],p.CONFIG)
