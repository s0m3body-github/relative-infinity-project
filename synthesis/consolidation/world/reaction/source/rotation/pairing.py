"""Diagnose field angular momentum on exact frequency shells."""
from math import pi,tau
import numpy as np
from .. import combined as c, release as r
from . import turn as t


def transform(x):
    """Normalized transform of (1-r²/R²)^3 on the ball, x=|k|R."""
    out = np.empty_like(x,dtype=float)
    small = x<3
    a = x[small]
    term = np.ones_like(a)
    out[small] = term
    for j in range(1,18):
        term *= -a*a/(2*j*(2*j+9))
        out[small] += term
    a = x[~small]
    prev = np.sin(a)/a
    val = (prev-np.cos(a))/a
    for j in range(1,4):
        prev,val = val,(2*j+1)*val/a-prev
    out[~small] = 945*val/a**4
    return out


def angular(order):
    z,w = np.polynomial.legendre.leggauss(order)
    z = z[:,None]
    phi = tau*np.arange(2*order)/(2*order)
    s = z**4+(1-z*z)**2*(np.cos(phi)**4+np.sin(phi)**4)
    d,o = (1+s)/4,(3-s)/6
    return np.array([np.sum(u*w[:,None])/(4*order) for u in (d,o,np.sqrt(d*o))])


def cube(limit):
    """Complete sphere of integer wave vectors. Reduce signs and permutations first."""
    y,z = np.tril_indices(limit+1)
    yz = y*y+z*z
    yz4 = y**4+z**4
    weights = np.where(z==0,1.,2.)*np.where(y==0,1.,2.)*2
    table = np.zeros((4,limit**2+1))
    for x in range(1,limit+1):
        keep = (y<=x)&(yz<=limit**2-x*x)
        b,k = y[keep],z[keep]
        q = x*x+yz[keep]
        mult = weights[keep]*np.where(k==x,1.,np.where((x==b)|(b==k),3.,6.))
        s = (x**4+yz4[keep])/q.astype(float)**2
        d,o = (1+s)/4,(3-s)/6
        for row,v in zip(table,(mult,mult*d,mult*o,mult*np.sqrt(d*o))):
            np.add.at(row,q,v)
    i = np.flatnonzero(table[0])
    return (i,*table[:,i])


def spectrum(box,cut):
    if box in ("space","fine"):
        pitch = .5 if box=="space" else .25
        k = tau*np.arange(pitch,cut+pitch,pitch)
        # 2π times d³k/(2π)³ after integrating over the sphere.
        radial = 2*pitch*k*k
        radial[-1] *= .5
        mean = angular(64)
        return (k,*(radial*v for v in (.4,.4,mean[2])))
    side = int(box)
    q,count,d,o,m = cube(side*cut)
    return (tau/side*np.sqrt(q),*(tau/side**3*v for v in (d,o,m)))


def weights(spec,width):
    k,d,o,m = spec
    power = transform(k/width)**2
    return (k*k,d*power,o*power),m*power


def compare(spec,width,n,step):
    a = c.TIMES[step]
    dt = 1/(n*a)
    nt = r.cycle_weights(n,a).shape[1]
    modes,m = weights(spec,width)
    lam,d,o = modes
    kernels = t.kernel(modes,dt,nt)
    orbit = kernels.copy()
    orbit[2] = t.kernel((lam,m,m),dt,nt)[0]
    def peak(x):
        return float(np.max(np.abs(x)))
    def reading(z):
        pos = z["positive"]
        return dict(peak=pos["change"],end=pos["final"],tilt=z["tilted_rest"]["change"],
                    forward=z["forward"]["final"],reverse=z["reverse"]["final"],
                    field=pos["cycles"][-1][3],cross=pos["cycles"][-1][5])
    out = []
    for mass in r.MASSES:
        shell,split = [t.response(modes,n,a,mass,prepared=u,paths=True) for u in (kernels,orbit)]
        if shell["status"]!="ok" or split["status"]!="ok":
            out.append(dict(status=shell["status"]))
            continue
        err = {label:max(z["error"][label] for z in (shell,split)) for label in shell["error"]}
        err.update(path=peak(shell["q"]-split["q"]),same_energy=peak(shell["energy"]-split["energy"]),
                   cauchy=max(0.,float(np.max(m-np.sqrt(d*o))))/mass)
        if np.array_equal(d,o):
            err["symmetry"] = peak(shell["angular"]-shell["angular"][0])
            err["no_spin"] = shell["tilted_rest"]["induced"]
        out.append(dict(status="ok",errors=err,shell=reading(shell),orbit=reading(split),
                        rest=shell["tilted_rest"]["induced"],inertia=shell["inertia"],
                        mixed=[float(m.sum()),float(np.sqrt(d*o).sum())],
                        rate=shell["positive"]["rates"][-1]))
    return out
