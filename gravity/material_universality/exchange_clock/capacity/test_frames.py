import unittest

import numpy as np
from . import frames as b
from . import carry as c


class PassiveBoost(unittest.TestCase):
    def test_scaling(self):
        du,dv = .18,.097
        for h in b.H:
            q = 1/np.sqrt(h)
            self.assertAlmostEqual(np.sqrt(dv/h),q*np.sqrt(dv))
            self.assertAlmostEqual(1/np.sqrt(du*h),q/np.sqrt(du))
            self.assertAlmostEqual(np.sqrt(dv/h*du*h),np.sqrt(du*dv))

    def test_coordinate_change(self):
        for layout in ("free","matched","wide"):
            u,v = c.mesh(64,layout,[[889],[101]])
            z = b.experiment(u,v,5/16,b.CONFIG)
            self.assertEqual(z["rewind"][:,2:].max(),0.)
            self.assertEqual(z["wraps"].max(),0.)
            self.assertEqual(z["boost"][:,[0,3,5,6,8,9]].max(),0.)
            self.assertEqual(z["aperture_shift"][:,[0,3,5,6,8,9]].max(),0.)
            for m in (1,2,4,7):
                self.assertGreater(z["boost"][:,m].max(),0.)
            self.assertGreater(z["visible_error"][:,8].max(),0.)
        with self.assertRaises(ValueError):
            c.reduce([],b.CONFIG)
