"""Couple the actual density, momentum and stress waves before any mode reduction."""
from math import sqrt, tau, ceil
import numpy as np
from . import links
from . import release as model


def scalar(b,alpha):
    n = len(b[0])
    return n*sum(links.slope("common",q,i,False,alpha) for i,q in enumerate(b))


def vector(f,sector,alpha):
    def d(i,forward):
        return len(f)*links.slope("common",f,i,forward,alpha)/sqrt(2)
    if sector=="diagonal":
        return d(0,True),-d(1,True)
    return d(1,False),d(0,False)


def calibration(a,b,f,alpha):
    # The static Green function uses the real-space wave impulse.
    impulse = np.zeros_like(f)
    impulse[0,0,0] = 1.
    lam = np.fft.fftn(sum(model.lap_i(impulse,i,alpha) for i in range(3))).real
    lam[0,0,0] = np.inf
    def power(x):
        return abs(np.fft.fftn(x))**2
    constant = .5*power(a)/lam
    slope = (constant-2*sum(map(power,b)))/lam
    return (tau*float(constant.sum()),tau*float(slope.sum()-f.sum()**2),
            tau*len(f)**3*float(np.sum(f*f)))


def run_tensor(n,width,sector,steps,alpha=links.PREVIOUS):
    dt = 1/(n*steps)
    mass = model.MASSES[0]
    spring = mass*model.OMEGA**2
    f = model.window(n,width)
    f = f[:,None,None]*f[None,:,None]*f[None,None,:]
    b = vector(f,sector,alpha)
    a = scalar(b,alpha)
    c0,c1,contact = calibration(a,b,f,alpha)
    eff = mass-contact-c1
    if eff<=0:
        raise ArithmeticError("nonpositive inertia")
    norm = tau*n**3
    # Channel order is 00, 0x, 0y and the unit spatial pattern.
    # The vector components are half a time step behind the scalar ones.
    now = np.zeros((*f.shape,4))
    old = now.copy()
    last = q = 1.
    path = [q]
    residual = scale = 0.
    adverse = dict(momentum=0.,early=0.,trace=0.,double=0.)
    def keep(label,value):
        v = float(value/spring)
        if abs(v)>abs(adverse[label]):
            adverse[label] = v
    def size(x):
        return float(np.max(np.abs(x)))
    for _ in range(ceil(n*steps/2)):
        speed = (q-last)/dt
        obs = now[...,0]
        acc = -sum(model.lap_i(now,j,alpha) for j in range(3))
        acc[...,0] += a*(q-1)
        for i,k in enumerate(b,1):
            acc[...,i] -= k*speed
        rho = .5*norm*np.sum(a*obs)
        dv = [(now[...,i]-old[...,i])/dt for i in (1,2)]
        dvnew = [v+dt*acc[...,i] for i,v in enumerate(dv,1)]
        def work(d):
            return -2*norm*sum(np.sum(k*w) for k,w in zip(b,d))
        mom = work(dvnew)
        stress = norm*np.sum(f*acc[...,3])
        # Solve the local acceleration equation before advancing the stress wave.
        qdd = float((-spring*q+rho+mom+stress-c0*(q-1))/eff)
        acc[...,3] += qdd*f
        keep("momentum",-mom)
        keep("early",work(dv)-mom)
        keep("trace",rho)
        keep("double",c0*(q-1)-c1*qdd)
        rate = (obs-old[...,0])/dt
        div = scalar((now[...,1],now[...,2]),alpha)
        residual = max(residual,size(rate+div))
        scale = max(scale,size(rate),size(div))
        for lhs,rhs in zip(dvnew,vector(now[...,3],sector,alpha)):
            residual = max(residual,size(lhs+rhs))
            scale = max(scale,size(lhs),size(rhs))
        last,q = q,2*q-last+dt**2*qdd
        path.append(q)
        old,now = now,2*now-old+dt**2*acc

    modes = model.bath(n,width,sector,alpha)
    reference = model.evolve(modes,n,steps,mass,history=True)
    err = max(abs(x/y-1) for x,y in ((c0,modes[2]),(c1,modes[3]),(eff,reference["inertia"])))
    return dict(c0=c0,c1=c1,inertia=eff,calibration=err,adverse=adverse,residual=residual,
                scale=scale,constraint=residual/scale,path_error=float(max(abs(np.array(path)-
                reference["path"]))),trajectory=path,oscillator=reference["path"])
