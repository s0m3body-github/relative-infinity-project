import unittest
import numpy as np
from . import reentry as r


class Recovery(unittest.TestCase):
    def test_histories(self):
        # Independent direct traversal through every gate, including final timing shifts.
        v = np.linspace(-3.,3.,15)
        a,b = r.tables("nominal",64,1025)(v)[:,1:3].T
        h,k = r.tables("nominal",64,1025)(v)[:,3:5].T
        n = 16
        phase = r.phases("jitter",n//2)
        q = r.propagate(v,a,b,h,k,.001,phase)
        for t in (0.,7.e-6,-13.e-6):
            state = np.zeros((n//2+1,len(v)),complex)
            state[0],state[1] = h,k
            for segment in range(4):
                if segment==2:
                    u = b*np.exp(1j*r.p.K*v*.001*r.T)
                    state[0],state[1] = (a*state[0]-u.conj()*state[1],
                                         u*state[0]+a.conj()*state[1])
                for j in (range(1,n//2) if segment%2==0 else range(n//2-1,0,-1)):
                    moment = r.f.times(j,.001)[segment]+(t if segment==3 else 0.)
                    u = b*phase[segment,j]*np.exp(1j*r.p.K*v*.001*moment)
                    state[j],state[j+1] = (a*state[j]-u.conj()*state[j+1],
                                           u*state[j]+a.conj()*state[j+1])
            np.testing.assert_allclose(np.sum(abs(state)**2,axis=0),1.,atol=5.e-9)
            np.testing.assert_allclose(state[0],q[0],atol=1.e-9)
            z = sum(x*np.exp(-1j*r.p.K*v*.001*i*t) for i,x in enumerate(q[1]))
            np.testing.assert_allclose(state[1],z,atol=1.e-9)

    def test_perfect(self):
        v = np.linspace(-1.,1.,19)
        b = -1j*np.ones_like(v)
        a = b*0
        h,k = np.ones_like(v)/np.sqrt(2),b/np.sqrt(2)
        q = r.propagate(v,a,b,h,k,.0003,r.phases("locked",15))
        np.testing.assert_allclose(abs(q[0])**2,.5)
        np.testing.assert_allclose(abs(q[1][-1])**2,.5)
        np.testing.assert_allclose(q[1][:-1],0.)
        np.testing.assert_allclose(q[2],q[1][-1])
        np.testing.assert_allclose(q[3],1.)
