"""Formation must start without a solitary wave. Tests use one for detector calibration only."""
import unittest
import numpy as np
from . import formation as f


class Formation(unittest.TestCase):
    def test_detector(self):
        x = f.m.grid(24,60)
        z = f.m.profile(x,.60,0.,0.)
        r = f.core(x,z,24)
        self.assertAlmostEqual(r["a"],.60,places=6)
        self.assertAlmostEqual(r["shape"],1.,places=7)
        self.assertAlmostEqual(r["rate"],np.cos(.60),places=6)
        self.assertLess(r["conversion_error"],.00001)

    def test_preparation(self):
        x = f.m.grid(24,70)
        for k in f.PREPS:
            z = f.launch(x,k,2.4,1.4,24)
            self.assertAlmostEqual(np.sum(abs(z)**2)/24,2.4)
            self.assertLess(abs(f.m.observe(x,z,0.)["P"]),1.e-10)
            self.assertLess(abs(f.m.observe(x,z,0.)["current"]),1.e-10)
            self.assertLess(f.m.overlap(z,f.m.profile(x,.60,0.,0.)),.997)

    def test_no_reversal(self):
        x = f.m.grid(16,54)
        z = f.launch(x,"smooth",2.4,1.4,16)
        step = f.m.stepper(16,0.,mass=0.)
        for _ in range(24*16):
            z = step(z)
        self.assertLess(f.core(x,z,16)["inside"],1.e-12)

    def test_linear(self):
        coarse = f.run("linear/2.4","smooth","1.4","16")
        row = f.run("linear/2.4","smooth","1.4","32")
        self.assertLess(abs(row["energy_change"]),abs(coarse["energy_change"])/3)
        self.assertLess(row["late"]["fraction"],.25)
        self.assertLess(row["norm_error"],1.e-8)
        self.assertLess(abs(row["energy_change"]),.0005)
