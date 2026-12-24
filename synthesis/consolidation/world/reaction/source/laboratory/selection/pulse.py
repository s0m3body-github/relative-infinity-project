"""Coherent two-port pulses, two surviving paths, and an ensemble detector."""
from math import cos, log, pi, sin, sqrt
import numpy as np
from foundations.five_dimensional_model.clock_and_fall.ring.timing import bragg_paths
from .bounds import phase, S


POP = (.25,.50,.75)
RES = {"lo":(256,64,96),"hi":(512,128,192)}
DESIGNS = ("train","brake","pair","single")
BIASES = (-4,-2,0,2,4)


def velocities(res):
    return np.linspace(-.016,.016,RES[res][0]+1)


def pulse(v,area,fwhm,steps,phi=0.):
    """SU(2) first column, with time in seconds and v in m/s."""
    sigma = fwhm*1.e-6/sqrt(8*log(2))
    length = 12*sigma
    dt = length/steps
    d = phase.K*v
    a,b = np.ones_like(v,dtype=complex),np.zeros_like(v,dtype=complex)
    profile = np.exp(-.5*((np.arange(steps)+.5)*12/steps-6)**2)
    for omega in area*profile/(dt*profile.sum()):
        f = np.hypot(d,omega)
        s,c = .5*dt*np.sinc(f*dt/(2*pi)),np.cos(f*dt/2)
        u,t = c+1j*s*d,-1j*s*omega
        a,b = u*a+t*b,t*a+u.conj()*b
    return a*np.exp(-.5j*d*length),b*complex(cos(phi),sin(phi))


def fringe(n,first,mirror,last):
    a,b = first
    _,m = mirror
    c,d = last
    # The upper cloud enters fast, the lower slow. Each of the two branches
    # takes one central mirror kick and (n/2 - 1) up/down kick pairs.
    pairs = (-abs(m)**2)**(n//2-1)
    A = np.array([a.conj(),b])*pairs*(-m.conj())*c
    B = np.array([-b.conj(),a])*pairs*m*(-d.conj())
    return 4*A*B.conj()


def optics(design,bias,res):
    v = velocities(res)
    d = v-bias*.001
    steps = RES[res][2]
    g = np.exp(-.5*(v/.002)**2)
    g[[0,-1]] *= .5
    g /= g.sum()
    def transfer(area,width):
        return pulse(d,area,width,steps)
    last = transfer(pi/2,30)
    full = transfer(pi,60)
    if design not in DESIGNS:
        raise ValueError(design)
    if design!="train":
        g *= abs(full[1])**54
    if design=="pair":
        g *= abs(transfer(pi,200)[1])**4
    if design=="single":
        g *= abs(transfer(pi,300)[1])**2
    mass = g.sum()
    out,velocity,gain = {},{},{}
    for n in (4,52):
        z = g*fringe(n,last,full,last)
        out[str(n)] = z
        m = abs(z[1])
        gain[str(n)] = float(m.sum())
        mean = float(v@m/m.sum())
        velocity[str(n)] = [1000*mean,1000*sqrt(((v-mean)**2@m)/m.sum())]
    areas,prepared = [],[]
    minimum = None
    if design=="train" and bias:
        # A change in the first pulse area has generator norm at most 1/2.
        # Thus |P''| <= 1 for the mean population, including the split operator
        # discretization. Enclose interpolation between all adjacent areas.
        grid = np.linspace(0.,pi,129)
        pgrid = [float(g@(abs(transfer(x,30)[0])**2)/mass) for x in grid]
        minimum = [min(pgrid)-(pi/128)**2/8-1.e-10,min(pgrid)+1.e-10]
    for p in POP:
        lo,hi = 0.,pi
        if minimum:
            if minimum[0]>p:
                areas.append(None)
                prepared.append(None)
                continue
            k = next((k for k,y in enumerate(pgrid) if y<=p),None)
            if not k:
                raise ValueError("Population requires tighter area integration.")
            lo,hi = grid[k-1:k+1]
        for _ in range(34):
            mid = (lo+hi)/2
            first = transfer(mid,30)
            prob = float(g@(abs(first[0])**2)/mass)
            if prob>p:
                lo = mid
            else:
                hi = mid
        if abs(prob-p)>2.e-9:
            raise ValueError("Unattainable fast-path population.")
        areas.append(mid)
        prepared.append(prob)
        out[str(p)] = g*fringe(52,first,full,last)
    return dict(design=design,bias_mm_s=bias,mass=float(mass),velocity_mm_s=velocity,gain=gain,
                areas=areas,prepared=prepared,minimum_fast=minimum,
                weights={s:[x.real.tolist(),x.imag.tolist()] for s,x in out.items()})


def path(h,channel,tau,v,n):
    """Unscaled phases and two position gradients per cloud and velocity."""
    w,s,z,d = np.asarray(list(phase.time_samples(h,n))).T
    t = np.array([x+phase.T+tau for start in (-phase.T,0.) for x,_ in
                  phase.gauss4(start,start+phase.T,n)])
    mid = z+dict(upper=1,wide=0,lower=-1)[channel]*s
    dz = s if channel=="wide" else s/13
    kernel = bragg_paths.axis_table()
    def segment(u):
        z = mid+u[:,None]*t
        def cloud(l):
            a,b = (kernel((z-l+x).ravel()).reshape(3,len(u),len(w)) for x in (dz,-dz))
            return -S*((a-b)@w)
        return np.stack((cloud(0.),cloud(d)),axis=1)
    return np.concatenate([segment(v[j:j+32]) for j in range(0,len(v),32)],axis=2)


def read(a,w,scale):
    """Phase and derivative of the angular readout, for each cloud then differenced."""
    dark = w.sum(axis=1)
    z = w*np.exp(1j*a[0])
    light = z.sum(axis=1)
    if min(abs(dark).min(),abs(light).min())<1.e-10:
        raise ValueError("Unresolved interference phase.")
    raw = np.angle(light/dark)
    grad = ((z*a[1:]).sum(axis=2)/light).real
    return scale*np.r_[raw[0]-raw[1],grad[:,0]-grad[:,1]]
