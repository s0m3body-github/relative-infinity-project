import unittest

import numpy as np
from . import area as a, carry as c, coupled as f


class LocalArea(unittest.TestCase):
    def test_local_rotation(self):
        for m in c.MODES:
            for cell in (.00005,.00001,.001):
                for code in (4.,8.,16.):
                    p,q,d,s = a.factors(m,cell,code)
                    self.assertAlmostEqual(d*d+q*s,1.)
                    self.assertAlmostEqual(d,1-p*q)
                    self.assertAlmostEqual(s,p*(1+d))
                    t = m*np.sqrt(cell)/4
                    self.assertAlmostEqual((2*t/(1+t*t))/(code*np.sqrt(cell)),s)

    def test_quantization(self):
        x = np.array([2.**-22,2.**-16,2.**-11])
        self.assertEqual(a.area_code(x,20)[0],0.)
        np.testing.assert_array_equal(a.area_code(x,26),x)
        u,v = c.mesh(64,"wide",[[778],[132]])
        z = f.cross(u,v,5/16,a.CONFIG)
        self.assertEqual(z["joint"][:,3:].max(),0.)
        self.assertEqual(z["rewind"][:,4::2].max(),0.)
        self.assertGreater(z["signal_error"][:,4,-1].max(),z["signal_error"][:,8,-1].max())
        self.assertEqual(z["wraps"][:,3:].max(),0.)
        cfg = f.setup(u,v,np.ones(2),a.CONFIG)
        self.assertEqual(cfg["range"].reshape(-1).tolist(),[1.,1.]+[.5]*6)
