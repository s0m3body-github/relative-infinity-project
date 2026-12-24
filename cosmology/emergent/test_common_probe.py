"""An external scale changes both matter and the potential only in the new probe."""
import unittest
from . import common_probe as q
import numpy as np


class Probe(unittest.TestCase):
    def test_isolated(self):
        for power in (0,2):
            z = q.uniform("AC",.05,768,176,power)
            self.assertLess(abs(z["derivative_error"]),1.e-7)
            if power==2:
                self.assertLess(abs(z["ratio"]),1.e-8)
                self.assertLess(abs(z["S_over_E"]-1.),1.e-8)
            else:
                self.assertLess(z["S_over_E"],.99)

    def test_finite_pressure(self):
        z = q.uniform("AB",.05,96,144,2)
        self.assertGreater(abs(z["S_over_E"]-1.),1.e-5)
        self.assertLess(abs(z["scale_error"]),1.e-8)
        self.assertLess(abs(z["pressure_closure"]),1.e-9)

    def test_motion(self):
        v = q.motion("A",.05,768,176)
        self.assertAlmostEqual(v["one"]["unit"],1.,delta=1.e-8)
        self.assertLess(v["half"]["unit"],.999)
        self.assertLess(v["one"]["old"],.99)

    def test_static_nonuniform(self):
        z = q.spatial("AB",.05,384,176)
        self.assertGreater(abs(z["contrast"]),1.e-5)
        self.assertLess(z["charge"],1.e-9)
