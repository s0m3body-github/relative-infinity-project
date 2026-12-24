"""One material deformation coupled to a retarded lattice with calibrated static terms."""
from math import log, pi, tau, ceil
import numpy as np
from . import links

SECTORS = ("diagonal","shear")
OMEGA = 8*tau
MASSES = (2.e7,2.e9)


def window(n,width):
    x = np.arange(n)
    if not width:
        return (x==0).astype(float)
    v = np.minimum(x,n-x)*(width/n)
    y = np.where(v<1,1+np.cos(pi*v),0.)
    return y/y.sum()


def factor(sector,width,order=48):
    # Continuum profile power relative to the point quadrupole.
    z,w = np.polynomial.legendre.leggauss(order)
    z = z[:,None]
    phi = tau*np.arange(2*order)/(2*order)
    x,y = np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi)
    v = z*z+((x*x-y*y)**2/4 if sector=="diagonal" else x*x*y*y)
    if width:
        for a in (x,y,z):
            b = a*OMEGA/(width*pi)
            v *= (np.sinc(b)/(1-b*b))**2
    return float((v*w[:,None]).sum()/(4*order)*2.5)


def bath(n,width,sector,alpha=links.PREVIOUS):
    # Group equal modes under cubic permutations and independent sign changes.
    # Return frequency squared, coupling squared and the two static subtractions.
    m = n//2
    a = np.arange(m+1)
    j,k = np.tril_indices(m+1)
    x = np.repeat(a,(a+1)*(a+2)//2)
    y = np.concatenate([j[:(i+1)*(i+2)//2] for i in a])
    z = np.concatenate([k[:(i+1)*(i+2)//2] for i in a])
    side = np.full(m+1,2.)
    side[[0,-1]] = 1.
    mult = side[x]*side[y]*side[z]*np.where(x==z,1.,np.where((x==y)|(y==z),3.,6.))
    profile = abs(np.fft.rfft(window(n,width)))**2
    weights = tau*mult*profile[x]*profile[y]*profile[z]
    p = 4*np.sin(a*pi/n)**2
    total = p[x]+p[y]+p[z]
    def symbol(i):
        return n*n*p[i]*links.factor(p[i],total,alpha)**2
    g,h,t = symbol(x),symbol(y),symbol(z)
    lam = g+h+t
    length = np.where(lam==0,1.,lam)
    s = (g*g+h*h+t*t)/length**2
    W = (1+s)/4 if sector=="diagonal" else (3-s)/6
    W[0] = 0.
    # W = 1/3 + U/(2 lambda^2) at nonzero frequency after the cubic average.
    c0 = float(np.sum(weights*lam*(W-1/3)))
    c1 = float(np.sum(weights*(W-1)))
    return lam,weights*W,c0,c1


def kernel_error(sector):
    worst = 0.
    for x,y,z in ((.04,.22,.71),(.8,.1,.1),(.4,.4,.7)):
        lam = x+y+z
        u = (x-y)**2/4 if sector=="diagonal" else x*y
        w = (lam**2-lam*(x+y)+u)/lam**2
        for s in (-.7,.03,.5,1.1,3.):
            p = (s*s-s*(x+y)+u)/(lam-s)
            worst = max(worst,abs(p-u/lam-(w-1)*s-w*s*s/(lam-s)))
    return worst


def cycle_weights(n,a):
    period = a*n/8
    tick = np.arange(ceil(4*period))
    start = np.arange(4)[:,None]*period
    return np.maximum(0,np.minimum(start+period,tick+1)-np.maximum(start,tick))/period


def evolve(modes,n,a,mass,closed=True,history=False):
    lam,b,c0,c1 = modes
    dt = 1/(a*n)
    limit = 4/dt**2
    total = float(b.sum())
    eff = mass-total
    out = dict(mass=mass,contact=c0,slope=c1,coupling=total,inertia=eff,
               field_margin=float(1-lam.max()/limit))
    if eff<=0:
        return dict(out,status="inertia")
    if lam.max()>=limit:
        return dict(out,status="field")
    margin = 1-OMEGA**2/limit-float(np.dot(b,limit/(limit-lam)))/mass
    if margin<=0:
        return dict(out,status="step",margin=margin)
    qold = q = 1.
    old = np.zeros_like(lam)
    now = old.copy()
    weights = cycle_weights(n,a)
    spring = mass*OMEGA**2
    energy,positions = [],[q]
    for j in range(weights.shape[1]):
        restore = lam*now
        accel = (-spring*q-float(b@restore))/eff if closed else -OMEGA**2*q
        qnext = 2*q-qold+dt**2*accel
        nxt = 2*now-old+dt**2*(accel-restore)
        v = (qnext-q)/dt
        dv = (nxt-now)/dt
        mech = q*qnext+v*v/OMEGA**2
        field = float(b@(dv*dv+restore*nxt))/spring
        cross = -2*v*float(b@dv)/spring
        energy.append([mech,field,cross])
        positions.append(qnext)
        qold,q = q,qnext
        old,now = now,nxt
    e = np.array(energy)
    cycles = weights@e
    rates = [8*log(a[0]/c[0]) for a,c in zip(cycles,cycles[1:])]
    if history:
        out["path"] = positions
    return dict(out,status="ok",margin=margin,cycles=cycles.tolist(),last=energy[-1],
                drift=float(np.max(abs(e.sum(axis=1)-1))),rates=rates,
                end=positions[-1],min_mechanical=float(e[:,0].min()))


def lap_i(x,i,alpha=links.PREVIOUS):
    v = links.slope("common",x,i,True,alpha)
    return -len(x)**2*links.slope("common",v,i,False,alpha)


def real(n,width,sector,a,mass,modes):
    # Evolve w'' + L w = (q-q_initial) rho. Only finite spatial differences
    # occur in the return. Form P(L) rho once using self-adjointness.
    lam,b,_,_ = modes
    f = window(n,width)
    rho = f[:,None,None]*f[None,:,None]*f[None,None,:]
    x,y,z = [lap_i(rho,i) for i in range(3)]
    p = sum(lap_i(z,i) for i in range(3))
    if sector=="diagonal":
        p += (lap_i(x-y,0)-lap_i(x-y,1))/4
    else:
        p += lap_i(y,0)
    eff = mass-float(b.sum())
    local = float(b@lam)
    dt = 1/(n*a)
    path = [1.]
    old = np.zeros_like(rho)
    now = old.copy()
    prev = q = 1.
    for j in range(a*n//2):
        force = tau*n**3*np.sum(p*now)-local*(q-1)
        acc = (-mass*OMEGA**2*q+force)/eff
        nxt = 2*now-old+dt**2*((q-1)*rho-sum(lap_i(now,i) for i in range(3)))
        old,now = now,nxt
        prev,q = q,2*q-prev+dt**2*acc
        path.append(float(q))
    return np.array(path)


def compare(n,width,sector):
    modes = bath(n,width,sector)
    a,mass = 2,MASSES[0]
    closed = evolve(modes,n,a,mass,history=True)
    free = evolve(modes,n,a,mass,False,True)
    path = real(n,width,sector,a,mass,modes)
    return dict(trajectory=float(max(abs(path-closed["path"]))),drift=closed["drift"],
                open_drift=free["drift"],feedback=float(max(abs(path-free["path"]))),
                real=path.tolist(),spectral=closed["path"],open_loop=free["path"])
