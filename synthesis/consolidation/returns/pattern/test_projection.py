"""An undistorted pulse has constant projected phase after correcting for its clock."""
import unittest
import numpy as np
from . import projection as p


class Projection(unittest.TestCase):
    def test_spectral_signs(self):
        for j in ("0","16"):
            modes = p.modes(j)
            self.assertLess(modes["left"]["velocity"],0.)
            self.assertAlmostEqual(modes["left"]["velocity"],-modes["right"]["velocity"])
            self.assertAlmostEqual(modes["left"]["mass"],modes["right"]["mass"])

    def test_shifted(self):
        for j in ("0","16"):
            x = p.o.g.m.grid(16,310)
            for tag,m in p.modes(j).items():
                s = np.sinh(m["rapidity"])
                state = p.o.g.wave(x-m["velocity"]*400-2.,m["angle"],s,0.)*np.exp(-400j*m["centre_rate"])
                sample = p.inspect(x,state,16,p.o.fields(state,16,"0"),m,400,2.,48)
                self.assertAlmostEqual(sample["overlap"],1.)
                self.assertLess(abs(sample["phase"]),1.e-10)
                self.assertLess(abs(sample["Q"]-m["Q"]),.001)
                self.assertLess(abs(sample["mass"]-m["mass"]),.001)
