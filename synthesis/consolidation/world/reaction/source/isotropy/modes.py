"""One source and one wave symbol at fixed pitch across all three rules."""
from fractions import Fraction as F
from math import ceil,pi,sqrt,tau
import json
import numpy as np
from . import witness as w
from .. import combined as c
from ..rotation import turn as t,local
from ..rotation.flux.isolated.drive import smooth as drive,placement

FIXED = json.loads((w.HERE/"witness_results.json").read_bytes())
NAMES = dict(full="3-full-2-0",mean="3-mean-2-0")
PLACES = dict(pair=2,four=4,six=6,eight=8)


def inputs(model):
    z = FIXED["rows"][NAMES[model]]
    if not z["ok"] or FIXED["flags"]:
        raise ValueError("unverified filter")
    return F(z["b"]),F(z["y"]),list(map(F,z["h"])),(F(z["lo"])+F(z["hi"]))/2


def clock(model,step):
    if step!="native":
        return c.TIMES[step]
    if model=="old":
        return c.TIMES["clock"]
    return 1/sqrt(float(40*inputs(model)[0]/3))


def filter_axis(model,x,y,z):
    P = x+y+z
    if model=="old":
        return 1-(c.ALPHA+1/24)*P+x/24
    b,g,h,d = inputs(model)
    b,g,d = map(float,(b,g,d))
    val = (1-b*P+x/24+d*P**2-(b/12+5*g/22)*(x*x+y*y+z*z)
           -(b/24+5*g/11)*x*P+(3/640+g/2)*x*x)
    for (i,j,k),a in zip(w.EXTRA,h,strict=True):
        u = y**j*z**k
        if j!=k:
            u += y**k*z**j
        val += float(a)*x**i*u
    return val


def bank(model,n,width,shape,L,places=PLACES):
    m = n*L
    i,j,k,mult = t.indices(m)
    base = tau/L**3*mult*t.profile(m,width*L,shape,i,j,k)
    base[0] = 0.
    p = 4*np.sin(np.arange(m//2+1)*pi/m)**2
    x,y,z = p[i],p[j],p[k]
    u,v,r = [n*n*q*filter_axis(model,q,a,b)**2 for q,a,b in ((x,y,z),(y,x,z),(z,x,y))]
    lam = u+v+r
    for g in (u,v,r):
        g[1:] /= lam[1:]
    out = {"first":base*(1+u*u+v*v+r*r)/4}
    for pl in places:
        if pl=="old":
            f = np.ones_like(p)
        else:
            phase = np.arange(len(p))*(tau/m)
            f = sum(float(a)*np.cos((d-.5)*phase) for d,a in placement.taps(PLACES[pl]).items())**2
        l,m0,h = f[i],f[j],f[k]
        out[pl] = base*((r+u*v)*l*m0+(v+u*r)*l*h+(u+v*r)*m0*h)/3
    return lam,out


def plane(lam,bank,pl,normal):
    h = local.tensors(normal)[1]
    return (lam,*(x*bank["first"]+(1-x)*bank[pl] for x in h))


def pulses(n,a):
    out = {"spike":np.array([0.,1.,0.])}
    for inv in (8,16):
        length = n*a/inv
        f = np.sin(pi*np.arange(ceil(length)+1)/length)**4
        f[0] = f[-1] = 0.
        out[str(inv)] = f
    return out


def work(lam,b,n,a):
    dt = 1/(n*a)
    x = .5*dt*np.sqrt(lam)
    if x.max()>=1:
        raise ArithmeticError("unstable free wave")
    theta = 2*np.arcsin(x)
    out = {pl:{} for pl in PLACES}
    names = ("first",*PLACES)
    weighted = np.array([b[k] for k in names])*lam**2
    for key,f in pulses(n,a).items():
        d = len(f)-1
        if key=="spike":
            power = np.ones_like(theta)
        else:
            def geom(multiple):
                y = (theta/tau+int(key)*dt*multiple+.5)%1-.5
                return d*np.sinc(d*y)/np.sinc(y)*np.exp(1j*pi*(d-1)*y)
            amp = (6*geom(0)-4*(geom(1)+geom(-1))+geom(2)+geom(-2))/16
            power = abs(amp)**2
        scale = d*np.sinc(d*theta/pi)/np.sinc(theta/pi)
        pair = dt**2*np.array([.5*(weighted@power),weighted@(power*scale)])
        for i,pl in enumerate(PLACES,1):
            row = drive.line(pair[:,[0,i]],dt)
            if min(row[:2])<=0 or not np.isfinite(row).all():
                raise ArithmeticError("pulse")
            out[pl][key] = row
    return out


def real_check(model,n):
    # Compose shifts in real space. Compare with the separate exact bond
    # expansion and the grouped material polynomial, including the shear shifts.
    S,polynomial = w.symbol(*inputs(model))
    gen = w.bonds(polynomial)
    def p(x,i):
        return 2*x-np.roll(x,1,i)-np.roll(x,-1,i)
    def slope(x,i,forward):
        value = np.zeros_like(x)
        for powers,weight in S.items():
            term = x
            for j,count in enumerate(powers):
                for _ in range(count):
                    term = p(term,(i+j)%3)
            value += float(weight)*term
        if forward:
            return n*(np.roll(value,-1,i)-value)
        return n*(value-np.roll(value,1,i))
    def lap(x):
        return -sum(slope(slope(x,i,True),i,False) for i in range(3))
    unit = np.zeros((n,n,n))
    unit[0,0,0] = 1.
    real = lap(unit)/n**2
    out = {"links":float(max(abs(real[r]+float(v)) for r,v in gen.items())),
           "uniform":abs(float(real.sum()))}
    lam,b = bank(model,n,12,"sphere",1)
    f = t.density(n,12,"sphere")
    for pl,num in PLACES.items():
        z = placement.shift(f,num)
        B = [slope(z,i,False)/sqrt(2) for i in (1,0)]
        A = sum(slope(g,j,False) for j,g in enumerate(B))
        stress = lap(z)
        total = .5*np.vdot(A,A)-2*sum(np.vdot(g,lap(g)) for g in B)+np.vdot(stress,stress)
        out[pl] = float(abs(tau*n**3*total/(b[pl]@lam**2)-1))
    return out
