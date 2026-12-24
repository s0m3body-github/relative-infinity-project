import unittest

import numpy as np


class OneOrbit(unittest.TestCase):
    def test_clock_limits(self):
        from . import star as a
        f = np.array([.92,1.])
        v = np.array([0.,.1])
        for k in a.LAWS:
            if k != "omit":
                np.testing.assert_allclose(a.clock(k,f,v),[.92,np.sqrt(.9)])
        self.assertLess(a.clock("p50",.9,.05),a.clock("add",.9,.05))
        self.assertGreater(a.clock("m50",.9,.05),a.clock("add",.9,.05))

    def test_old_spectra_and_shifted_progression(self):
        from . import star as a
        p = np.array(a.fit.START)
        t = np.array([-1.,2.,11.,18.32,18.55])
        old = a.d.traces("gr",p,t,2.e-12)
        record = a.orbit(p,t)
        np.testing.assert_allclose(a.read(record,"gr"),old,atol=2.e-6,rtol=1.e-10)
        for k in a.LAWS:
            np.testing.assert_allclose(a.read(record,k,True),a.read(record,k),
                                       rtol=2.e-11,atol=2.e-8)
        bad = a.read(record,"gr",True,True)
        self.assertGreater(np.max(abs(bad[2]-old[2])),1.)
        self.assertGreater(np.max(abs(record["em"]-t)),.001)
        self.assertLess(float(np.max(abs(record["closure"]))),1e-8)
        with self.assertRaises(ValueError):
            a.reduce([],0)
