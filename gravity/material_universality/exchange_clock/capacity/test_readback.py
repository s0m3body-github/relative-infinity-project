import unittest

import numpy as np
from . import carry as c, halves, readback as r


class Checks(unittest.TestCase):
    def test_matched(self):
        u,v = c.mesh(64,"wide",[[911],[122]])
        a = c.experiment(u,v,.5,halves.CONFIG)
        z = r.matched(u,v,16)
        for k in ("power","signed","coherent","flux","signal_error","broken"):
            np.testing.assert_allclose(z[k][:,2],a[k][:,8,2,0],atol=1.e-13)
        self.assertLess(z["rewind"][:,2:].max(),1.e-24)
        self.assertGreater(z["rewind"][:,1].max(),0.)
        self.assertTrue(np.all(z["wraps"]==0))
        self.assertGreater(z["change"][:,3:].max(),0.)

    def test_bad_material_set(self):
        with self.assertRaises(ValueError):
            r.materials({"summary":{}})
