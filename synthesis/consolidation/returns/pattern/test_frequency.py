"""An energy slope at fixed momentum has different units from a total phase law."""
import unittest
import numpy as np
from . import frequency as f


class Slopes(unittest.TestCase):
    def test_sign_and_fixed_momentum(self):
        for s in (-.4,.4):
            r = f.slopes("0",.6,s,.001,48)
            self.assertAlmostEqual(r["velocity"],s/np.hypot(1.,s),places=5)
            self.assertAlmostEqual(r["omega"],np.cos(.6)/np.hypot(1.,s),places=5)
            self.assertGreater(r["fixed_launch"]-r["omega"],.09)

    def test_alternative(self):
        for name in ("third","1"):
            r = f.slopes(name,.6,.4,.001,48)
            self.assertAlmostEqual(r["velocity"],.4/np.hypot(1.,.4),places=5)
            self.assertLess(r["omega"],.75)

    def test_unequal_predictions(self):
        a,b = [f.slopes("0",q,0.,.001,48) for q in (.60,.85)]
        self.assertGreater(b["E"],a["E"])
        self.assertLess(b["omega"],a["omega"])
