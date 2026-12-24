"""Exact local forcing moments using integer source correlations and a quadratic root."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb,ceil,tau
import numpy as np
from ... import response as s
from ..... import directions

C,B,A = directions.poly()
ZERO = (0,0,0)


def poly(x):
    return C+B*x+A*x*x


@lru_cache(None)
def bracket():
    lo,hi = F(0),F(1,24)
    assert poly(lo)>0>poly(hi) and 2*A*hi+B<0
    for _ in range(144):
        mid = (lo+hi)/2
        if poly(mid)>0:
            lo = mid
        else:
            hi = mid
    return lo,hi


def multiply(x,y):
    # Constant and linear coefficients modulo A a^2 + B a + C.
    z = x[1]*y[1]
    return (x[0]*y[0]-C*z/A,x[0]*y[1]+x[1]*y[0]-B*z/A)


def add(x,y,t=1):
    return tuple(a+t*b for a,b in zip(x,y))


def interpolate(values):
    # Sample index j denotes 24a = j. Evaluate the forward-difference series.
    v = list(values)
    result,term = (F(0),F(0)),(F(1),F(0))
    for j in range(len(values)):
        result = add(result,term,v[0])
        v = [b-a for a,b in zip(v,v[1:])]
        term = multiply(term,(F(-j,j+1),F(24,j+1)))
    return result


def enclose(z):
    lo,hi = sorted(z[0]+u*z[1] for u in bracket())
    sign = 1 if lo>0 else -1 if hi<0 else 0
    if not sign and z!=(0,0):
        raise ArithmeticError("root interval unresolved")
    return sign,float((lo+hi)/2)


def plus(*terms):
    out = {}
    for d,w in terms:
        for i,v in d.items():
            out[i] = out.get(i,0)+w*v
    return {i:v for i,v in out.items() if v}


def times(*args):
    out = {ZERO:1}
    for arg in args:
        new = {}
        for (x,y,z),c in out.items():
            for (i,j,k),v in arg.items():
                key = (x+i,y+j,z+k)
                new[key] = new.get(key,0)+c*v
        out = new
    return out


class Moments:
    """Average products of axial second differences against the squared form factor."""
    def __init__(self,twice):
        r = ceil(twice/2)
        u = 4*np.arange(-r,r+1,dtype=np.int64)**2
        f = np.maximum(0,twice**2-u[:,None,None]-u[None,:,None]-u[None,None,:])**3
        # The largest entry fits in int64. Convert before summation or multiplication.
        self.f = f.astype(object)
        self.norm = int(self.f.sum())**2
        self.corr = {}
        self.cache = {}

    def correlation(self,d):
        key = tuple(sorted(d,reverse=True))
        if key not in self.corr:
            v = self.f
            a = tuple(slice(i,None) for i in key)
            b = tuple(slice(None,-i or None) for i in key)
            self.corr[key] = int(v[a].ravel()@v[b].ravel()) if v[a].size else 0
        return self.corr[key]

    def value(self,powers):
        key = tuple(sorted(powers,reverse=True))
        if key not in self.cache:
            def coeff(p):
                return [(i,(-1)**i*(2 if i else 1)*comb(2*p,p+i)) for i in range(p+1)]
            x,y,z = map(coeff,key)
            total = sum(a*b*c*self.correlation((i,j,k))
                        for i,a in x for j,b in y for k,c in z)
            self.cache[key] = F(total,self.norm)
        return self.cache[key]

    def integrate(self,terms):
        return sum(c*self.value(p) for p,c in terms.items())


def sample(m,j,place):
    # Integer sparse polynomials in p_i = 2 - 2 cos(k_i).
    one = {ZERO:1}
    p = [{x:1} for x in ((1,0,0),(0,1,0),(0,0,1))]
    total = plus(*[(v,1) for v in p])
    g = []
    for v in p:
        t = plus((one,24),(v,1),(total,-j-1))
        g.append(times(v,t,t))
    lam = plus(*[(v,1) for v in g])
    x,y,z = g
    filt = []
    for v in p[:2]:
        f = plus((one,4),(v,-1))
        if place=="four":
            c = plus((one,8),(v,1))
            f = times(f,c,c)
        filt.append(f)
    den = (4 if place=="pair" else 256)**2
    diag = plus((times(lam,lam),1),(times(x,x),3))
    off = plus((times(lam,z),1),(times(x,y),1))
    w = plus((diag,den),(times(*filt,off),-4))
    return (m.integrate(w)/(4*den*24**4),
            m.integrate(times(w,lam))/(4*den*24**6))


def fourier(twice,place,step):
    # Use unit pitch and an auxiliary period exceeding every contributing displacement.
    m = 2*ceil(twice/2)+32
    lam,d,o = s.t.modes(m,2*m/twice,"sphere",place,s.c.ALPHA)
    u = 1/s.c.TIMES[step]**2
    x = lam/m**2
    a,b = [(u/(tau*m**3))*v*x**2 for v in (d,o)]
    return [float((a-b).sum()),float((a-b)@(2-u*x))],float(max(a.sum(),b.sum()))


def calculate(twice):
    m = Moments(twice)
    result = {}
    for place in ("pair","four"):
        values = [sample(m,j,place) for j in range(7)]
        a = interpolate([v[0] for v in values[:5]])
        b = interpolate([v[1] for v in values])
        cases = {}
        for step,u in (("clock",(F(5,9),F(40,3))),("half",(F(1,4),0)),
                       ("quarter",(F(1,16),0))):
            terms = [multiply(u,a),multiply(u,add(add(a,a),multiply(u,b),-1))]
            signs,v = zip(*(enclose(x) for x in terms))
            floats,scale = fourier(twice,place,step)
            err = max(abs(q-r) for q,r in zip(v,floats))/scale
            cases[step] = dict(exact=[list(map(str,t)) for t in terms],sign=list(signs),
                               value=list(v),fourier=floats,scale=scale,error=err)
        result[place] = cases
    return result
