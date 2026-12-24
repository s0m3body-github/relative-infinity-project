"""Direct actuator controls including both physical orientations."""
import unittest
from . import real


class Actuator(unittest.TestCase):
    def test_symmetric_controls(self):
        for axis in ("axis","body","skew"):
            row = real.run(f"32-16-sphere-four-{axis}-clock-spike-native-four")
            self.assertLess(max(row["errors"].values()),1.e-10)
            if axis=="body":
                self.assertLess(abs(row["contrast"]),1.e-10)
            else:
                self.assertLess(row["contrast"],0.)

    def test_changes(self):
        a,b = [real.run(f"32-16-product-pair-axis-clock-8-{setting}-{rule}")
               for setting,rule in (("native","pair"),("fixed","adjusted"))]
        for z in (a,b):
            self.assertLess(max(z["errors"].values()),1.e-10)
        self.assertAlmostEqual(a["contrast"],b["contrast"],places=10)
        self.assertGreater(abs(a["same"][1]-b["same"][1]),1.e-10)

    def test_independent_principal_work(self):
        row = real.run("32-16-sphere-four-axis-half-16-control-adjusted")
        self.assertLess(max(row["errors"].values()),1.e-10)
        self.assertGreater(row["first"][0],0.)
        self.assertGreater(row["second"][0],0.)
