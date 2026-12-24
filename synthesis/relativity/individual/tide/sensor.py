"""Bound the effect of spatial sampling and finite field readings on both ends."""
from fractions import Fraction as F
from functools import cache

import numpy as np

from .. import brown as r
from . import source

I = r.I
RS = F(695700000,299792458)
RADII = (2,4,8,16)
BITS = (20,8,12,16,28,0)  # 0 selects unquantized samples.
SAMPLES = (4096,32768,262144)


def spacing(state, divisor):
    x,y,a = [I(F(float(v))) for v in state[:3]]
    w = 2*r.PI/F(r.P)
    return a*RS/r.cbrt((x+y)*F(r.EC.T_SUN)/(w*w))/divisor


def error2(h, bits):
    t = h*h
    if t.low<=0 or 2*t.high>=1 or bits<0:
        raise ValueError("invalid tide stencil")
    q = I(F(1,2**bits) if bits else 0)
    dx = 4*t/(1-t) + 2*q/t
    dy = 8*t/(1-2*t) + q/t
    return (dx*dx + dy*dy)/9


def floor(h, bits):
    err = error2(h,bits)
    if err.high >= 1:
        return None
    projection = 1-err/2
    return (projection*projection).low


def direction(phase, h, bits):
    """Residual bearing exp(i*(measured double angle - true double angle))."""
    x,y = np.cos(phase), np.sin(phase)
    def local(a,b):
        u = 1/np.hypot(x-a*h,y-b*h)
        if bits:
            u = np.rint(u*2**bits)/(2**bits)
        return u
    dx = local(1,0)+local(-1,0)-local(0,1)-local(0,-1)
    dy = (local(1,1)+local(-1,-1)-local(-1,1)-local(1,-1))/2
    size = np.hypot(dx,dy)
    z = (dx+1j*dy)/np.where(size==0,1.,size)
    return z*(x-1j*y)**2, size>0


@cache
def inherited():
    old = r.c.survey()["prior_prompt_witness"]
    state = [*old["masses"],*old["radii"],84.4]
    return state,source.circular(r.P,old["masses"],old["radii"],0)


def sample(divisor, bits, n):
    state, model = inherited()
    width = spacing(state,divisor)
    h = float(width.low)
    bound = floor(width,bits)
    theta = 2*np.pi*(np.arange(n)+.5)/n
    delays = 2*np.pi/r.P*np.array([0,*model["seconds"]])
    ok = np.ones(n,dtype=bool)
    raw = {}
    for end,ages in (("near",delays),("far",max(delays)-delays)):
        wave,reverse = 0j,0j
        for weight, age in zip(model["weights"], ages, strict=True):
            z, valid = direction(theta-age,h,bits)
            ok &= valid
            wave += weight*z.conj()
            reverse += weight*z*np.exp(4j*(theta-age))
        raw[end] = np.abs(wave)**2, np.abs(reverse)**2
    out = dict(h=h,valid=int(ok.sum()),n=n,power_floor=None if bound is None else float(bound),
               u_squared=float(error2(width,bits).high))
    if not ok.all():
        if bound is not None:
            raise ArithmeticError("resolved by bound but not by detector")
        return dict(**out,status="unresolved")
    for end,(p,q) in raw.items():
        if max(p)>1+2.e-13 or (bound is not None and min(p)<float(bound)-2.e-13):
            raise ArithmeticError("power outside interval")
        out[end] = dict(min=float(p.min()),max=float(p.max()),average=float(p.mean()),
                        reversed=float(q.mean()))
    out["reversed_error"] = abs(1-out["near"]["reversed"])
    return dict(**out,status="bounded" if bound is not None else "samples only")


def ends(interval):
    return [float(interval.low),float(interval.high)]


def orbital(state,spin):
    """Direct luminosity and binding derivative, with the separation in light seconds."""
    m1,m2,a,b,i = (I(F(float(v))) for v in state)
    m1,m2 = m1*F(r.EC.T_SUN), m2*F(r.EC.T_SUN)
    a,b = a*RS,b*RS
    w = 2*r.PI/F(r.P)
    total = m1+m2
    mu = m1*m2/total
    sep = r.cbrt(total/(w*w))
    k1 = F(299792458,1000)*w*sep*m2/total*r.cos_bound((90-i)*r.PI/180)
    inertia = (m1*a*a+m2*b*b)/5
    derivative = mu*total/(2*sep*sep) - 3*spin*inertia*w*w/(2*sep)
    if derivative.low<=0:
        raise ValueError("unstable orbital response")
    # Squaring an unscaled ~1e-13 current loses most of the 96-bit grid.
    # Keep both factors in units of 1e-6 and consume the 1e12 reporting factor.
    current = 4_000_000*mu*sep*sep*w*w*w
    luminosity_scaled = 2*current*current/5
    rate = -3*F(r.P)*luminosity_scaled/(2*sep*derivative)
    return dict(reference=rate,k1=k1)


def evaluation(state):
    lo, hi = map(F,r.band())
    zero,full = [orbital(state,spin) for spin in (0,1)]
    p = floor(spacing(state,2),20)
    if p is None:
        raise ArithmeticError("no finite field bound")
    rates = zero["reference"]*I(p,1)
    # Increasing spin increases the magnitude for both choices of coupling.
    every = rates.hull(full["reference"]*I(p,1))
    eight = r.b.interval(r.EIGHT)
    def inside(t):
        return lo <= t.low <= t.high <= hi
    # Compare printed optical endpoints as decimals, including 0.277 at the boundary.
    valid = all(abs(F(str(v))-F(str(mid)))<=2*F(str(sd)) for box in (r.BOX,r.c.BROAD)
                for v,(mid,sd) in zip(state,box))
    k1 = zero["k1"]
    return dict(state=state,k1=ends(k1),power_floor=float(p),zero=ends(rates),every=ends(every),
                optical=valid and F("606.9")<=k1.low<=k1.high<=F("626.9"),
                zero_pass=inside(rates),all_spin_pass=inside(every),
                eight=bool(eight[0]<=every.low<=every.high<=eight[1]),
                eleven_possible=r.b.interval(r.ELEVEN) is not None,
                dyadic96=dict(zero=[rates.a,rates.b],every=[every.a,every.b],floor=int(p*I.unit)))
