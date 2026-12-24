import unittest
import numpy as np
from . import microwave as m


class StorageTest(unittest.TestCase):
    def test_signed_centroid_and_positive_store(self):
        from .budget import account
        for i in range(4):
            run=account(m.physical(i),m.calibration(i)[1],.001)
            self.assertGreater(run["storage_ns"],0.)
            self.assertLess(abs(run["closure_ns"]),1e-6,str(run))
            self.assertLess(abs(run["energy_error"]),1e-8)
            self.assertLess(abs(run["largest_tick_error"]),1e-8)
            self.assertGreater((1 if i in (0,2) else -1)*run["reflected_peak_ns"],0)

    def test_recovered_controls(self):
        from .budget import sweep
        powers,modulus,spectral,pulse,errors=sweep()
        self.assertEqual(len(modulus),26)
        self.assertEqual(len(spectral),26)
        self.assertAlmostEqual(powers[0],-152.1,delta=.1)
        self.assertAlmostEqual(powers[14],-138.1,delta=.1)
        self.assertAlmostEqual(pulse[0],269,delta=2)
        self.assertAlmostEqual(pulse[14],-72,delta=2)
        self.assertTrue(np.all(errors>=0.))
        self.assertTrue(np.all(np.diff(powers)>0))
