import unittest

import numpy as np
from . import coupled as f
from . import carry as c


class Checks(unittest.TestCase):
    def test_inactive_and_active(self):
        u,v = c.mesh(64,"free",[[124],[456]])
        for layout in ("free","matched","wide"):
            u,v = c.mesh(64,layout,[[124],[456]])
            z = f.cross(u,v,5/16,f.CONFIG)
            self.assertEqual(z["rewind"][:,4::2].max(),0.)
            self.assertGreater(z["rewind"][:,3::2].max(),0.)
            self.assertGreater(z["activity"][:,4::2,-1].min(),0.)
            self.assertEqual(z["wraps"][:,4::2].max(),0.)
            self.assertGreater(z["turn"][:,2].max(),0.)
            self.assertGreater(z["frame"][:,1].max(),0.)
            self.assertLess(z["turn"][:,3:].max(),1.e-23)
            self.assertEqual(z["frame"][:,3:].max(),0.)
            self.assertGreater(z["signed"][:,0].max(),0.)
            self.assertLess(z["signal_error"][:,6,-1].max(),1.e-6)
        with self.assertRaises(ValueError):
            f.reduce([],f.CONFIG)

    def test_budget_and_calibration(self):
        du = np.array([[.02,.04]])
        for h in (.5,.75,1.,4/3,2.):
            for name in ("local","count","marked"):
                g = f.response(du*h,h,name)
                np.testing.assert_allclose(g,f.response(du,1.,name),rtol=1.e-14)
        u,v = c.mesh(64,"free",[[124]])
        cfg = f.setup(u,v,np.array([1.]),f.CONFIG)
        self.assertEqual(cfg["range"].reshape(-1).tolist(),[1.,1.]+[.5]*6)
