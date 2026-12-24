import unittest

import numpy as np
from . import coupled as f, carry as c, area


class ReversibleRounding(unittest.TestCase):
    def test_signed_complements(self):
        from . import rounding as r
        x = np.arange(-3,3.125,.125)
        z = np.stack([x]*3,axis=0)[None,None]
        a,b = r.increment(z,False),r.increment(z,True)
        np.testing.assert_array_equal(a+b,np.stack([np.rint(2*x),2*np.rint(x),np.rint(2*x)])[None,None])
        np.testing.assert_array_equal(a,-r.increment(-z,False))
        np.testing.assert_array_equal(b,-r.increment(-z,True))
        np.testing.assert_array_equal(a[:,:,2],b[:,:,0])
        self.assertTrue(np.any(a!=b))

    def test_old_controls_and_rewind(self):
        from . import rounding as r
        u,v = c.mesh(32,"wide",[[778],[132]])
        for cfg,base in [(r.MARK,f.CONFIG),(r.AREA,area.CONFIG)]:
            z = f.cross(u,v,5/16,cfg)
            old = f.cross(u,v,5/16,base)
            for k in ("signed","other","power","other_power","signal_error","wraps","rewind"):
                np.testing.assert_array_equal(z[k][:,3:5],old[k][:,7:9])
                for i in (5,7):
                    np.testing.assert_array_equal(z[k][:,3],z[k][:,i])
            for k in ("signed_shift","square_shift","rewind","joint"):
                self.assertEqual(z[k][:,4::2].max(),0.)
            self.assertTrue(np.any(z["signal_error"][:,4]!=z["signal_error"][:,6]))
            self.assertGreater(z["rewind"][:,3].max(),0.)
            with self.assertRaises(ValueError):
                f.reduce([],cfg)
