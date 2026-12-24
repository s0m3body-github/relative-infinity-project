"""An isolated pulse, an enlarged box and an independent material recurrence."""
import unittest
import numpy as np
from . import pulse as p
from . import green as g
from ... import boundary,local
from .. import response as s


class Propagation(unittest.TestCase):
    def test_pulse(self):
        for L in (0,1,2):
            n,step,r = 32,"clock",20
            pulse = p.propagator(n,step,L,r)
            m = 128 if L==0 else n*L
            v = np.zeros((m,m,m))
            u = v.copy()
            v[0,0,0] = 1.
            x,y,z,_ = s.t.indices(2*r)
            for k in range(1,len(pulse)):
                np.testing.assert_allclose(pulse[k],v[x,y,z],atol=2.e-14,rtol=0.)
                u,v = v,2*v-u-local.lap(v)/(m*s.c.TIMES[step])**2

    def test_kernels(self):
        for n,w,L,shape,pl,axis in ((32,16,1,"sphere","pair","axis"),
                                    (48,16,2,"product","four","skew")):
            r = p.radius(n,w)
            a = p.transform(p.propagator(n,"clock",L,r),r)
            P,K = p.kernels(p.weights(n,w,shape,pl,axis),"clock",n,a)
            orig = s.bank(n*L,w*L,shape,pl,axis)
            lam,d,o = orig["modes"]
            orig["modes"] = lam/L**2,d/L**3,o/L**3
            orig["Z"] /= np.array([L**7,L**5,L**3])[None,:,None,None,None]
            full,_,_ = s.kernels(orig,n,"clock")
            np.testing.assert_allclose(K,full,atol=2.e-6,rtol=2.e-10)
            other = boundary.volume(n,w,shape,pl,L,"clock")
            h = local.tensors(axis)[1]
            ref = np.array([u*other["P"][0]+(1-u)*other["P"][1] for u in h])
            np.testing.assert_allclose(P,ref[:,:P.shape[1]],atol=1.e-5,rtol=1.e-10)

    def test_two_calibrations(self):
        n,w,shape,pl,axis = 32,16,"sphere","four","axis"
        z = g.Source(n,w,shape,pl,axis)
        box = z.read(g.periodic(z.radius,n),1)
        fixed = z.read(g.infinite(z.radius,112),0)
        step = "clock"
        a = s.c.TIMES[step]
        bank = s.bank(n,w,shape,pl,axis)
        r = p.radius(n,w)
        waves = p.transform(p.propagator(n,step,1,r),r)
        pair = p.kernels(p.weights(n,w,shape,pl,axis),step,n,waves)
        mass = s.t.r.MASSES[0]
        q,v,acc,curves = p.measure(n,step,mass,pair,box,box)
        other = s.compare(bank,n,step,0)
        np.testing.assert_allclose(curves,other["curves"],atol=1.e-10,rtol=0.)
        x,u,dd,_ = p.measure(n,step,mass,pair,box,fixed)
        self.assertGreater(local.peak(q-x),1.e-10)
        # Work with the unmodified periodic acceleration kernel and full q.
        dt = 1/(n*a)
        k = s.t.kernel(bank["modes"],dt,len(acc))[:2]
        tail = 2*k[:,1:-1]-k[:,2:]-k[:,:-2]
        for j in range(len(dd)):
            force = -mass*s.t.OMEGA**2*x[j]+(box["C0"]-fixed["C0"])@x[j]
            if j:
                force -= np.einsum("it,tip->ip",tail[:,:j],dd[j-1::-1])
            else:
                force += s.t.starts()[:,1]*mass*s.t.OMEGA/dt
            np.testing.assert_allclose(force/mass,(1-fixed["B"][:,None]/mass)*dd[j],
                                       rtol=2.e-11,atol=1.e-8)

    def test_fixed_real_field(self):
        n,w,shape,pl,axis = 32,16,"product","pair","skew"
        z = g.Source(n,w,shape,pl,axis)
        box = z.read(g.periodic(z.radius,n),1)
        fixed = z.read(g.infinite(z.radius,112),0)
        step,col = "clock",6
        mass = s.t.r.MASSES[0]
        dt = 1/(n*s.c.TIMES[step])
        r = p.radius(n,w)
        waves = p.transform(p.propagator(n,step,1,r),r)
        pair = p.kernels(p.weights(n,w,shape,pl,axis),step,n,waves)
        q,v,acc,curves = p.measure(n,step,mass,pair,box,fixed)
        x,kick = s.t.starts()[:,:,col].T
        body = s.r.Source(n,w,shape,pl,local.tensors(axis)[0],x)
        # Replace only the mechanical calibration. Retain the periodic held field.
        body.C0,body.C1 = fixed["C0"],fixed["C1"]
        now = np.zeros((10,n,n,n))
        now[0] = body.held
        old = now
        meter = s.current.Meter(n,axis,"four")
        u,total = np.zeros(2),0.
        for j in range(len(q)):
            lap,rot,_ = meter.fields(now)
            a,b,d = body.project(now)
            impulse = mass*s.t.OMEGA*kick if not j else np.zeros(2)
            other,dd = body.advance(now,old,lap,x,u,dt,mass,impulse,a,b)
            ag,bg,dg = body.project(rot)
            rate = (x@ag-u@bg+dd@dg+s.r.wedge(x,a-body.C0@x)
                    -s.r.wedge(u,b+body.C1@u)+s.r.wedge(dd,d))
            total += rate*dt/(mass*s.t.OMEGA)
            self.assertLess(abs(total-curves[1,j,col,-1]),1.e-10)
            np.testing.assert_allclose(x,q[j,:,col],atol=1.e-10,rtol=0.)
            u = u+dt*dd
            x = x+dt*u
            old,now = now,other
