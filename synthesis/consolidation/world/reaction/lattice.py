"""One retarded lattice propagator and its force. All lengths in box units."""
from fractions import Fraction as F
from itertools import product
from math import cos, sin, tau

import numpy as np


TABLES = {
    "axis": (F(1),0,0,0),
    "angular": (F(2,5),0,F(3,5),0),
    "spatial": (F(2,3),0,F(1,3),0),
    "faces": (F(2,15),F(4,5),0,F(1,15)),
    "corners": (F(2,15),0,F(3,5),F(4,15)),
    "middle": (F(2,15),F(2,5),F(3,10),F(1,6)),
}
DIRECTIONS = {s:[v for v in product(range(-2,3),repeat=3) if sum(a*a for a in v)==s]
              for s in range(1,5)}
OBS = ((3,0,0),(1,2,2))
R = 3/16


def offsets(name):
    for s,w in enumerate(TABLES[name],1):
        if w:
            for d in DIRECTIONS[s]:
                yield d,s,w/len(DIRECTIONS[s])


def moments(name):
    angular = gradient = sixth_a = sixth_b = F(0)
    for (x,y,z),s,w in offsets(name):
        d = F(x**4-3*x*x*y*y,s*s)
        angular += w*d
        gradient += w*s*d
        sixth_a += w*(x**6-5*x**4*y*y)/s
        sixth_b += w*(x**4*y*y-3*x*x*y*y*z*z)/s
    return dict(angular=angular,gradient=gradient,sixth=max(abs(sixth_a),abs(sixth_b)),
                sixth_a=sixth_a,sixth_b=sixth_b)


def drive(t,shape):
    if t<=0:
        return 0.,0.
    if t>=.25:
        return float(shape=="step"),0.
    x = 4*t
    if shape=="pulse":
        y = tau*x/2
        return sin(y)**8,16*tau*sin(y)**7*cos(y)
    coeff = (-56,28,-8,1)
    f = x+sum(c*sin(j*tau*x)/(35*j*tau) for j,c in enumerate(coeff,1))
    return f,4*128*sin(tau*x/2)**8/35


def symbols(name,n):
    # Even continuation on three axes. The odd part of each gradient is
    # stored as its real sine amplitude and contracted against -sin(k x).
    u = np.arange(n//2+1)*(tau/n)
    modes = np.ix_(u,u,u)
    shape = (len(u),)*3
    lap = np.zeros(shape)
    grad = np.zeros(shape)
    for s,w in enumerate(TABLES[name],1):
        if not w:
            continue
        positive = sorted({tuple(map(abs,q)) for q in DIRECTIONS[s]})
        for d in positive:
            f = float(w)/(s*len(positive))
            a,b,c = (k*v for k,v in zip(d,modes))
            yz = np.cos(b)*np.cos(c)
            lap += 6*f*(1-np.cos(a)*yz)
            if d[0]:
                grad += 3*n*f*d[0]*np.sin(a)*yz
    return u,lap,grad


def readers(n,u,grad):
    weights = np.full_like(u,2./n)
    weights[[0,-1]] = 1./n
    taps = []
    for point in OBS:
        factors = [np.cos(v*(n//16)*u)*weights for v in point]
        def basis(a,b,c):
            return a[:,None,None]*b[None,:,None]*c[None,None,:]
        value = basis(*factors)
        derivative = 0.
        for j,k in enumerate(point):
            if k:
                wave = -np.sin(k*(n//16)*u)*weights
                # Cubic permutation maps each derivative back to the x symbol.
                derivative = derivative+(k/3)*basis(wave,factors[(j+1)%3],factors[(j+2)%3])
        taps.append((value,derivative*grad))
    return taps


def step_space(name,n,steps,a,shape):
    now = np.zeros((n,n,n))
    old = now.copy()
    for j in range(steps):
        lap = np.zeros_like(now)
        for d,s,w in offsets(name):
            lap += (6*float(w)/s)*(np.roll(now,d,axis=(0,1,2))-now)
        past = old
        old = now
        now = 2*now-past+lap/a**2
        now[0,0,0] += 2*tau*n/a**2*drive(j/(n*a),shape)[0]
    out = []
    for point in OBS:
        loc = np.array(point)*(n//16)
        g = sum(3*n*float(w)/s*np.dot(point,d)/3*now[tuple(loc+d)] for d,s,w in offsets(name))
        out.append((now[tuple(loc)],g))
    return out


def run(name,n,a,shape,direct=False):
    if n%16 or a<2 or shape not in ("step","pulse"):
        raise ValueError("unresolved or unsupported history")
    u,lap,grad = symbols(name,n)
    taps = readers(n,u,grad)
    del grad
    op = 2-lap/a**2
    del lap
    if op.min() < -2 or op.max()>2:
        raise ArithmeticError("unstable recurrence")
    old,now = np.zeros_like(op),np.zeros_like(op)
    steps = n*a//2
    trace = []
    for j in range(steps):
        future = op*now
        future -= old
        future += 2*tau*n/a**2*drive(j/(n*a),shape)[0]
        old,now = now,future
        if (j+1)%(steps//8):
            continue
        t = (j+1)/(n*a)
        f,df = drive(t-R,shape)
        reference = (f/R,-f/R**2-df/R)
        samples = [[float(np.sum(now*v)) for v in tap] for tap in taps]
        errors = [[(x-reference[0])*R,(g-reference[1])*R**2] for x,g in samples]
        trace.append(dict(time=t,reference=reference,samples=samples,errors=errors))
    checks = {}
    if direct:
        check = step_space(name,n,steps,a,shape)
        checks["spatial_check"] = float(np.max(np.abs(np.array(check)-samples)))
    return dict(name=name,n=n,a=a,shape=shape,trace=trace,**checks)
