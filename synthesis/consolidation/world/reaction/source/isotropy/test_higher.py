"""Direct checks of the angular instrument on the unchanged field."""
import unittest
import numpy as np
from . import higher as h

v,m = h.v,h.m


class Higher(unittest.TestCase):
    def test_inverse(self):
        # Polynomial composition through degree two in |kh|^2.
        b,_,_,d = m.inputs("full")
        inv = [1,4*b,h.coefficient("full")-8*b*b]
        g = [1,-4*b,3*b*b+6*d]
        for j in (1,2):
            self.assertEqual(sum(g[i]*inv[j-i] for i in range(j+1)),0)

    def test_spin(self):
        case = ("mean",64,16,"sphere","eight","skew")
        E,_,pair,four = v.source(*case)
        z = v.packet(*case)
        for sites,old in ((2,pair),(4,four),(6,None),(8,None)):
            x,y = [h.rotate(a,"skew",sites) for a in E]
            if old is not None:
                np.testing.assert_allclose([x,y],old,atol=2.e-12,rtol=0.)
            dot = lambda a,b: np.einsum("i,ijkl,ijkl->",v.c.METRIC,a,b)
            self.assertLess(abs(dot(E[0],y)+dot(E[1],x)),1.e-10)
        spin = h.spectra(E,"skew",64,z["r"],(2,4))
        np.testing.assert_allclose(spin,z["Z"][1:3,:,0,1],atol=1.e-8,rtol=1.e-10)

    def test_return(self):
        model,n,w,shape,pl,axis = case = ("full",64,16,"sphere","eight","axis")
        z = v.packet(*case)
        spin = h.spectra(v.source(*case)[0],axis,n,z["r"])
        P,K,H = h.dynamic(z,spin,model,n,n,"clock")
        # Independent direct product on the periodic wave grid.
        b = m.inputs(model)[0]
        c = float(h.coefficient(model)/(4*b))
        i,j,k,_ = v.t.indices(n)
        p = 4*np.sin(np.pi*np.arange(n//2+1)/n)**2
        lam = v.q.symbol(model,p[i],p[j],p[k])
        a = m.clock(model,"clock")
        apply = v.resample(z["r"],n)
        basis = np.array([apply(x) for x in z["Z"][3,:,0,1]])*lam*c
        past,now = np.zeros_like(lam),np.ones_like(lam)
        for j in range(1,len(K)):
            direct = basis@now/(a*n)**2
            np.testing.assert_allclose(K[j,6,:,0,1],direct,rtol=1.e-9,atol=1.e-6)
            past,now = now,(2-lam/a**2)*now-past
        # The zero mode of the differentiated density is absent.
        self.assertAlmostEqual(H[0,1]/v.q.SCALE[1],
                               (basis[0,lam>0]/lam[lam>0]).sum()/n**2/v.q.SCALE[1],12)
        cal = v.field(z,v.q.infinite(model,z["r"],2*z["r"]+84),n,0)
        mass = v.t.r.MASSES[0]
        previous = v.p.measure(n,"clock",mass,v.dynamic(z,model,n,n,"clock"),cal,cal)
        raw,channels = h.histories(n,"clock",mass,P,K,H,cal)
        for i,name in enumerate(h.PRIOR):
            np.testing.assert_allclose(channels[name].sum(axis=-1),previous[3][i,:,:,3],
                                       rtol=0.,atol=1.e-10)
        self.assertEqual(len(channels),12)
        self.assertLess(np.max(abs(channels["extended_eight"][:,2]+
                                   channels["extended_eight"][:,3])),1.e-10)
        self.assertEqual(float(np.max(abs(channels["extended_eight"][:2,:,1]))),0.)
        self.assertGreater(float(np.max(abs(channels["extended_eight"][2:,:,1]))),0.)
