"""Bound the collision rate and its time derivative from local polynomial data."""
from functools import lru_cache
import math
import numpy as np
from . import pair as p, transport as t


@lru_cache(None)
def rule(k,degree):
    # Integrate squared profiles and their projection onto each Legendre basis.
    return np.polynomial.legendre.leggauss(max(2*k+1,k+degree//2+1))


def coefficients(left,right,centre,d,b,k,a,mesh,degree):
    """Orthonormal moments of the profile and ln(a) derivative at fixed y."""
    ratio,offset = a**(mesh-b), centre*a**(d-b)
    lo = np.maximum(left,(offset-1)/ratio)
    hi = np.minimum(right,(offset+1)/ratio)
    pos = hi>lo
    base = left[pos,None]
    span = right[pos,None]-base
    lo,hi = lo[pos,None],hi[pos,None]
    x,w = rule(k,degree)
    y = (hi+lo)/2+(hi-lo)*x/2
    weight = (hi-lo)*w/2
    u = ratio*y-offset
    du = (mesh-b)*ratio*y-(d-b)*offset
    z = np.maximum(0.,1.-u*u)
    f = ratio*p.norm(k)*z**k
    df = (mesh-b)*f-2*k*ratio*p.norm(k)*u*z**(k-1)*du
    basis = np.polynomial.legendre.legvander(2*(y-base)/span-1,degree)
    scale = np.sqrt((2*np.arange(degree+1)+1)/span)
    result = []
    for field in (f,df):
        coef = np.zeros((len(left),degree+1))
        coef[pos] = scale*np.einsum("ij,ijk->ik",field*weight,basis)
        norm = np.sum(field*field*weight)
        tail = norm-np.cumsum(np.sum(coef**2,axis=0))
        if np.min(tail)<-1.e-10*max(1.,norm):
            raise ArithmeticError("projection gained norm")
        result.append((coef,np.sqrt(np.maximum(0.,tail))))
    return result


def line(centre,d,b,k,a,mesh,n,offset,degree,split):
    edges = (np.arange(-4*n,4*n+1)+offset)/n
    left,right = edges[:-1], edges[1:]
    if split:
        radius = a**(b-mesh)-abs(centre)*a**(d-mesh)
        left,right = np.maximum(-radius,left),np.minimum(radius,right)
        live = right>left
        if not live.any():
            return (np.zeros(degree+1),)*4
        left,right = left[live],right[live]
    (x,ex),(dx,edx) = coefficients(left,right,-centre,d,b,k,a,mesh,degree)
    (y,ey),(dy,edy) = coefficients(left,right,centre,d,b,k,a,mesh,degree)
    def inner(array):
        return np.cumsum(np.sum(array,axis=0))
    return inner(x*y),ex*ey,inner(dx*y+x*dy),edx*ey+ex*edy


def multiply(x,ex,y,ey):
    return x*y, abs(x)*ey+abs(y)*ex+ex*ey


def estimates(mode,z,direction,k,a,mesh,n,phase,split):
    d,b,r = map(int,mode)
    degrees = sorted({0,1,2,4,2*k})
    order = degrees[-1]
    value,err = np.ones(order+1),np.zeros(order+1)
    rate,rate_err = np.zeros(order+1),np.zeros(order+1)
    for unit,off in zip(p.DIRECTIONS[direction],t.PHASES[phase]):
        q,eq,dq,edq = line(.5*z*unit,d,b,k,a,mesh,n,off,order,split)
        v,ev = multiply(value,err,dq,edq)
        w,ew = multiply(rate,rate_err,q,eq)
        rate,rate_err = v+w,ev+ew
        value,err = multiply(value,err,q,eq)
    _,_,c,demand,_ = p.geometry(mode,z,direction,k,a,.25)
    factor = demand/(2*c*a**(3*mesh))
    loss = factor*value
    bound = factor*err
    derivative = factor*(rate+3*(r-mesh)*value)
    derivative_err = factor*(rate_err+3*abs(r-mesh)*err)
    out = {}
    for i in degrees:
        # Keep the raw projection even if cancellation produces a negative overlap.
        raw = float(loss[i])
        f = max(0.,min(.5,raw))
        g = float(-derivative[i]/(1.-f))
        radius = float((derivative_err[i]+abs(g)*bound[i])/max(.5,1.-f-bound[i]))
        if not all(map(math.isfinite,(raw,g,radius,bound[i]))):
            raise ArithmeticError("nonfinite projected response")
        out[i] = dict(raw=raw,loss=f,g=g,bound=float(bound[i]),radius=radius)
    return out


def decision(value,radius,band):
    if band[0] <= value-radius and value+radius <= band[1]:
        return True
    if value+radius < band[0] or value-radius > band[1]:
        return False
    return None
