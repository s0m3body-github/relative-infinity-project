"""Evolve the held two-component source and record its local angular current."""
from math import tau,ceil
import numpy as np
from .. import local as l, turn as t
from ... import release as r, combined as c
from .current import Meter,METRIC

LAUNCH = ("first","second","positive","negative","tilted_rest","forward","reverse")
OMEGA = r.OMEGA


def wedge(x,y):
    return x[0]*y[1]-x[1]*y[0]


def peak(x):
    return float(np.max(np.abs(x)))


class Source:
    def __init__(self,n,width,shape,place,basis,q0):
        self.norm = tau*n**3
        A,B,S = l.source(n,width,shape,place,basis)
        self.C0,self.C1,self.contact = l.calibration(A,B,S)
        point = np.zeros((n,n,n))
        point[0,0,0] = 1.
        lam = np.fft.rfftn(l.lap(point)).real
        lam[0,0,0] = np.inf
        field = np.fft.irfftn(np.fft.rfftn(A@q0)/lam)
        self.held = np.roll(field,n//2,axis=(0,1,2))
        # Furthest vertex is inside the envelope plus two filtered differences
        # and the placement offsets. Keep the actual source on its own sites.
        extent = ceil(n/width)-1+5
        sl = slice(n//2-extent,n//2+extent+1)
        self.box = (slice(None),sl,sl,sl)
        self.patterns = []
        for u in (A[...,None,:],B,S):
            full = np.roll(u,n//2,axis=(0,1,2))
            small = full[sl,sl,sl].copy()
            full[sl,sl,sl] = 0.
            if np.any(full):
                raise ValueError("source extends past its prepared sites")
            self.patterns.append(np.ascontiguousarray(small.transpose(4,3,0,1,2)))
        self.mask = np.concatenate(self.patterns,axis=1)*METRIC[None,:,None,None,None]

    def project(self,u):
        terms = self.norm*np.einsum("icxyz,cxyz->ci",self.mask,u[self.box])
        return terms[0],terms[1:4].sum(axis=0),terms[4:].sum(axis=0)

    def advance(self,now,old,lap,q,v,dt,mass,impulse,a,b):
        other = 2*now-old-dt**2*lap
        local = other[self.box]
        A,B,S = self.patterns
        local[0:1] += dt**2*np.einsum("i,i...->...",q,A)
        local[1:4] -= dt**2*np.einsum("i,i...->...",v,B)
        _,next_b,_ = self.project(other)
        stress = -self.project(lap)[2]
        force = a+(next_b-b)/dt+stress-self.C0@q+impulse/dt
        qdd = np.linalg.solve(mass*np.eye(2)-self.contact-self.C1,force-mass*OMEGA**2*q)
        local[4:] += dt**2*np.einsum("i,i...->...",qdd,S)
        return other,qdd


def run(n,width,shape,place,normal,step,index,launch,rule,*,meter_class=Meter):
    mass = r.MASSES[index]
    dt = 1/(n*c.TIMES[step])
    nt = r.cycle_weights(n,c.TIMES[step]).shape[1]
    units = np.array([mass*OMEGA**2,mass*OMEGA,mass*OMEGA])
    basis,h = l.tensors(normal)
    col = LAUNCH.index(launch)
    q0,kick = t.starts()[:,:,col].T
    impulse = mass*OMEGA*kick
    src = Source(n,width,shape,place,basis,q0)
    meter = meter_class(n,normal,rule)
    radii = [9] if n==32 else [n//4,5*n//16]
    assert min(radii)>=ceil(n/width)-1+8
    now = np.zeros((10,n,n,n))
    now[0] = src.held
    old = now
    last = q = q0
    v = np.zeros(2)
    a0,b0,c0 = src.project(now)
    prev = None
    curve = [q]
    motion,torques,material,readings = [],[],[],[]
    for tick in range(nt+1):
        field = meter.fields(now)
        if tick==0:
            prev = field
        a,b,d = src.project(now)
        diff = (d-c0)/dt
        kinetic = v@v/OMEGA**2+last@q
        mechanical = wedge(last,v)/OMEGA
        link_E = (last@src.C0@q-v@src.C1@v-q@a0-last@a-v@(b-b0)-2*v@diff)/units[0]
        link_J = (wedge(v,c0)-wedge(last,src.C1@v+b+diff))/units[1]
        material.append([kinetic,mechanical,link_E,link_J])
        if tick<nt:
            other,qdd = src.advance(now,old,field[0],q,v,dt,mass,
                                    impulse if not tick else np.zeros(2),a,b)
            def injected(g):
                ag,bg,dg = src.project(g)
                return q@ag-v@bg+qdd@dg
            source = injected(field[1])+wedge(q,a)-wedge(v,b)+wedge(qdd,d)
            static = -wedge(q,src.C0@q)-wedge(v,src.C1@v)
            torques.append(np.array([source,static,injected(field[2])])*dt/units[1])
            vnext = v+dt*qdd
            qnext = q+dt*vnext
            if tick==0:
                supply = [float(impulse@vnext/units[0]),float(wedge(q,impulse)/units[1])]
            curve.append(qnext)
            motion.append(wedge(q,vnext)/OMEGA)
        else:
            other = now
        readings.append([meter.cut(R,dt,now,old,other,field,prev) for R in radii])
        if tick<nt:
            prev,old,now = field,now,other
            a0,b0,c0 = a,b,d
            last,q,v = q,qnext,vnext
    # Charge just after tick j is stored together with the outgoing flow up to j.
    measured = src.norm*np.array(readings)/np.tile(units,2)
    stored = measured[:,:,0:3]
    outgoing = dt*np.cumsum(measured[:-1,:,3:],axis=0)
    transferred = np.cumsum(torques,axis=0)
    source,static,spin = transferred.T
    torque = source+static
    mat = np.array(material)
    charge = mat[:,0:2]+mat[:,2:]
    total = charge[1:,None,:]+stored[1:,:,:2]+outgoing[:,:,:2]
    error = total-(charge[:1,None,:]+stored[:1,:,:2]+np.array(supply))
    error[:,:,1] -= torque[:,None]
    spin_check = stored[1:,:,2]-stored[:1,:,2]+outgoing[:,:,2]-spin[:,None]
    checks = dict(energy=peak(error[:,:,0]),angular=peak(error[:,:,1]),component=peak(spin_check),
                  static=peak(charge[0]+stored[0,:,:2]-[1,0]))
    if len(radii)>1:
        shell = np.diff(stored[1:]-stored[0]+outgoing,axis=1)
        checks["annulus"] = peak(shell)
    path_delta = None
    if place!="old" or normal=="axis":
        lam,d,o = t.modes(n,width,shape,place,c.ALPHA)
        modes = (lam,*(x*d+(1-x)*o for x in h))
        ref = t.response(modes,n,c.TIMES[step],mass,paths=True)
        checks["path"] = peak(np.array(curve)-ref["q"][:,:,col])
        path_delta = ref[launch]["change"]
    peak_index = np.argmax(abs(np.array(motion)))
    metrics = dict(defect=peak(torque),source=peak(source),static=peak(static),
                   no_spin=peak(torque-spin),without_interaction=peak(torque-mat[1:,3]),
                   out_J=peak(outgoing[:,:,1]),out_E=peak(outgoing[:,:,0]))
    traces = np.column_stack([mat[1:],transferred,torque,
                              *(np.column_stack([stored[1:,i],outgoing[:,i]]) for i in range(len(radii)))])
    return dict(error=checks,peak=metrics,radii=radii,dt=dt,supply=supply,previous=path_delta,
                signed_peak=float(motion[peak_index]),last=float(motion[-1]),trace=traces.tolist())
