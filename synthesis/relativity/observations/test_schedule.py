import unittest
import numpy as np
from . import schedule as s,calibration as c


class Schedule(unittest.TestCase):
    def test_sky(self):
        x,y,v,raw=s.inputs()
        fit,cov,_,_=c.direct()
        np.testing.assert_allclose(s.operator(x,v)@y,fit,atol=1.e-10)
        for kind in s.KINDS:
            mat=s.noise(kind,x,v,raw)
            b=s.operator(x,mat)
            np.testing.assert_allclose(b@x,np.eye(5),atol=1.e-10)
            np.linalg.cholesky(mat)
            if kind not in ("random","half"):
                np.testing.assert_allclose(np.diag(mat),np.diag(v))
        np.testing.assert_allclose(b@x,np.eye(5),atol=1.e-10)

    def test_bootstrap(self):
        x,y,v,_=s.inputs()
        rng=np.random.default_rng(42)
        for grouped in (False,True):
            ops,counts,lost=s.operators(x,v,rng,grouped,256)
            np.testing.assert_allclose(ops@x,np.tile([0,0,0,0,1],(len(ops),1)),atol=1.e-7)
            self.assertEqual(len(ops)+lost,256)
            for i in (0,15):
                w=np.tile(counts[i],2)/np.diag(v)
                ref=np.linalg.solve((x.T*w)@x,(x.T*w)@y)
                np.testing.assert_allclose(ops[i]@y,ref[-1],atol=1.e-8)
            if grouped:
                np.testing.assert_equal(counts[:,7::2],counts[:,8::2])
