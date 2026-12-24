import unittest

import numpy as np
from . import header as q, carry as c, coupled as f


class Header(unittest.TestCase):
    def test_cost(self):
        for n in (64,128,256,512):
            u,v = c.mesh(n,"free",[[22],[45]])
            du,dv = c.coefficients(u,v,None)
            for key,levels in zip(q.CONFIG["encodings"],(4,8,8)):
                p = q.code(du,dv,key)
                self.assertLessEqual(len(np.unique(p)),levels)
                self.assertLess((32*du*p).max(),8)
                for scale in (.5,2.,4/3,.75):
                    np.testing.assert_array_equal(p,q.code(du*scale,dv/scale,key))
        cfg = f.setup(u,v,np.ones(2),q.CONFIG)
        self.assertEqual(cfg["range"].reshape(-1).tolist(),
                         [1.,1.,.125,.125,.0625,.0625,.5,.5])

    def test_transfer(self):
        u,v = c.mesh(64,"wide",[[778],[132]])
        z = f.cross(u,v,5/16,q.CONFIG)
        self.assertEqual(z["joint"][:,3:].max(),0.)
        self.assertEqual(z["rewind"][:,4::2].max(),0.)
        self.assertGreater(z["signal_error"][:,6,-1].max(),z["signal_error"][:,8,-1].max())
        self.assertEqual(z["wraps"][:,3:].max(),0.)
