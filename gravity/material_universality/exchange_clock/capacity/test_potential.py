import unittest

import numpy as np
from . import ledger as m, potential as p


class Potential(unittest.TestCase):
    def test_equal_lift_distinct_moving_clocks(self):
        for law in m.f.LAWS:
            z = m.trace(128,.3,1/64,law,24,.21,"scalar",reverse=True)
            a = m.trace(128,.3,1/64,law,24,.21,"coin")
            self.assertLess(z["gauge"],1.e-11)
            self.assertAlmostEqual(z["values"]["lift"][0],a["values"]["lift"][0],places=9)
            self.assertAlmostEqual(z["values"]["lift"][0],z["values"]["moving_lift"][0],places=9)
            self.assertGreater(abs(z["values"]["moving_lift"][0]-a["values"]["moving_lift"][0]),.005)
            self.assertAlmostEqual(z["values"]["moving_lift"][5],z["values"]["lift"][5],delta=1.e-9)
            self.assertGreater(z["values"]["fall"][0],0.)
        with self.assertRaises(ValueError):
            m.reduce([],p.CONFIG)
