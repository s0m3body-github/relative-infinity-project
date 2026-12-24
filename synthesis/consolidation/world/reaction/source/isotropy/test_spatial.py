"""Independent checks for staggered placement, long bonds and the compact interpolation."""
import unittest
import numpy as np
from . import spatial as v


class Spatial(unittest.TestCase):
    def test_old(self):
        for shape,axis in (("product","axis"),("sphere","skew")):
            old = v.s.compact(64,16,shape,"four",axis)[1:]
            new = v.source("old",64,16,shape,"four",axis)
            for x,y in zip(old,new,strict=True):
                d = (y.shape[-1]-x.shape[-1])//2
                np.testing.assert_allclose(x,y[:,:,d:-d,d:-d,d:-d],rtol=0.,atol=2.e-11)

    def test_transfer(self):
        n,w,shape,pl,axis = 64,16,"sphere","four","axis"
        z = v.packet("old",n,w,shape,pl,axis)
        old = v.s.bank(n,w,shape,pl,axis)
        oldK,_,_ = v.s.kernels(old,n,"clock")
        P,K = v.dynamic(z,"old",n,n,"clock")
        self.assertLess(float(np.max(abs(K-oldK)))/v.q.SCALE[1],1.e-10)
        unit = v.field(z,v.q.periodic("old",z["r"],n),n,1)
        fixed = v.field(z,v.q.infinite("old",z["r"],136),n,0)
        for tag,i in (("C0",1),("C1",0)):
            self.assertLess(float(np.max(abs(unit[tag]-old[tag])))/v.q.SCALE[i],1.e-10)
        paths = v.p.measure(n,"clock",v.t.r.MASSES[0],(P,K),unit,unit)
        other = v.s.compare(old,n,"clock",0)
        np.testing.assert_allclose(paths[3],other["curves"],rtol=0.,atol=1.e-10)
        self.assertGreater(float(max(abs(fixed["B"]-unit["B"]))),1.e-6)

    def test_new(self):
        for model in ("full","mean"):
            z = v.packet(model,64,16,"sphere","eight","skew")
            x = v.field(z,v.q.periodic(model,z["r"],64),64,1)
            g = v.f.project(v.f.grid(model,64,16,"sphere",64,2.),"eight",z["h"])
            self.assertLess(max(v.check_field(x,g).values()),1.e-10)
            P,K = v.dynamic(z,model,64,64,"half")
            self.assertLess(float(np.max(abs(P-g["P"])))/v.q.SCALE[1],1.e-10)
