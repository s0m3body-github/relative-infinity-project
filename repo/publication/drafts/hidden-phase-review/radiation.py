"""Initial-data forecasts for the outgoing compact right mover.

Requires Python 3.10+, NumPy, SciPy, Numba, norming.py and data/branch.json.
No evolved fields, fitted trajectories or fitted complex rotations enter here.
"""
import cmath as cm
import json
from math import cos, cosh, exp, log, pi, sin, sinh, sqrt, tanh
from pathlib import Path

import numpy as np
from numba import njit
from scipy.integrate import quad

import norming

# Spatial cells per unit, terminal sinh(log|xi|), Gauss order, panels per unit
# for [0,2] and [2,cut] respectively.
LEVELS = ((32,16,8,12,4), (64,32,10,20,5), (128,64,12,32,6))
PARTS = 24
HERE = Path(__file__).parent
ROWS = json.loads((HERE/"data/branch.json").read_text())["rows"]


def score(coarse, middle, fine):
    grid = sorted(set([13+i/128 for i in range(257)] +
                      [14+s*4.**-k for k in range(9) for s in (-1,1)]))
    for rows in (coarse, middle, fine):
        if [r["j"] for r in rows] != grid:
            raise ValueError("incomplete or duplicated phase list")
    def changes(rows, prev):
        return {key:max(abs(r[key]-p[key]) if key!="phase" else
                        abs(cm.phase(cm.exp(1j*(r[key]-p[key]))))
                        for r,p in zip(rows,prev,strict=True))
                for key in ("shift","phase","tail_charge","edge_reading")}
    def checks(rows):
        return {key:max(abs(r[key]) for r in rows)
                for key in ("root","parity","trace_Q","trace_derivative","axis_error")}
    errors = checks(fine)
    step = changes(fine,middle)
    flags = [name for name,val in {**step,**errors}.items() if not val < 2e-6]
    if not all(0 <= r["tail_charge"] <= 2.4-8*r["a"] for r in fine):
        flags.append("radiation charge")
    if min(abs(r["phase_without_zero"]-r["phase"]) for r in fine)<1e-4:
        flags.append("phase controls overlap")
    intervals = {key:[min(r[key] for r in fine),max(r[key] for r in fine)]
                 for key in ("shift","phase","tail_charge","edge_reading","edge_prior","zero_offset")}
    return dict(flags=flags,points=len(fine),checks=[checks(x) for x in (coarse,middle,fine)],
                changes=[changes(middle,coarse),step],intervals=intervals,
                examples=[r for r in fine if r["j"] in (13.,13.5,14.,14.5,15.)])


def bump(x):
    return exp(-1/(1-(x/4)**2)) if abs(x)<4 else 0.


K = sqrt(.8/quad(lambda x:bump(x)**2,-4.,4.,epsabs=1e-14,epsrel=1e-13)[0])


def poles(row, level):
    phase = cm.exp(1j*pi*row["j"]/16)
    def field(x):
        f = K*(bump(x)+phase*.5*(bump(x+12)+bump(x-12)))
        return f,-f
    def shoot(h):
        w = cm.exp(h+1j*row["a"])
        lam = -1/cm.sqrt(w)
        root,gamma,deriv = norming.columns(field,lam,16.,(-.37,0.,.26)[level],0,
                                          (1e-10,2e-12,2e-13)[level],False)
        return w,lam,root,gamma,-lam**3*deriv/2
    w,lam,root,gamma,dw = shoot(row["h"])
    v,_,other,beta,dv = shoot(-row["h"])
    parity = max(abs(beta*gamma.conjugate()-1), abs(dv+(w*w*dw).conjugate()))
    return w,v,gamma,dw,gamma/(lam*dw*w),max(abs(root),abs(other)),parity


def stages(n):
    # Fourth-order product of two exponentials at the two Gauss nodes.
    c = sqrt(3)/6
    f = np.array([[K*bump(-4+(i+.5+s*c)/n) for s in (-1,1)] for i in range(8*n)])
    return ((.25+c)*f+(.25-c)*f[:,::-1]).ravel()/n


@njit
def packet(diag, off, steps):
    # First column of the unnormalized packet. The other column follows
    # by the symmetric profile and the real-axis reduction.
    a,b = 1.+0j,0j
    for f in steps:
        q = off*f
        r = sqrt(max(0.,-(diag*diag+q*q).real))
        m = sin(r)/r if r else 1.
        t = cos(r)+m*diag
        a,b = t*a+m*q*b,m*q*a+t.conjugate()*b
    return a,b


@njit
def affine(k, n, steps):
    # xi = sign*exp(asinh(k)). On both axes the two exponential generators
    # have imaginary eigenvalues for these inputs.
    ans = np.empty((2,2,len(k)),dtype=np.complex128)
    defect = 0.
    for i,x in enumerate(k):
        size = sqrt(1+x*x)+x
        for side in range(2):
            sign = 1-2*side
            d = -.5j*sign*x
            lam = (-1.+0j if side==0 else 1j)/sqrt(size)
            c = .5j*(lam+1/lam)
            u,v = packet(d/(2*n),c,steps)
            l,m = packet(d/(2*n),c*.5,steps)
            defect = max(defect,abs(abs(u)**2+sign*abs(v)**2-1),
                         abs(abs(l)**2+sign*abs(m)**2-1))
            p = u*cm.exp(8*d)
            ans[side,0,i] = l*l*p+m*m*p.conjugate()
            ans[side,1,i] = 2*l*m*v
    return ans,defect


def panels(lo,hi,count,g,w):
    dx = (hi-lo)/count
    return (lo+dx*(np.arange(count)[:,None]+(1+g)/2)).ravel(),np.tile(w*dx/2,count)


def quadrature(k, weights, n, steps):
    ab,defect = affine(k,n,steps)
    h = np.hypot(1.,k)
    s = np.array([[1.],[-1.]])*(h+k)
    return ab,s,weights/h,defect


def integrals(quadrature, y, w):
    ab,s,weight,_ = quadrature
    log_a = -2*np.log(abs(ab[:,0]+y*ab[:,1]))
    mass = weight*log_a/(2j*pi)
    # Positive Lebesgue measure on both axes. The reciprocal interval
    # reuses |alpha(1/xi)|=|alpha(xi)| for the even three-packet family.
    return (complex(np.sum(mass*abs(s)/(s-w))),
            complex(np.sum(mass*np.sign(s))),
            complex(np.sum(mass/abs(s)/(1/s-w))))


def pair(x):
    return [float(x.real),float(x.imag)]


def forecast(row,level,full,small):
    j,a,h = (row[k] for k in ("j","a","h"))
    w,v,gamma,dw,c,root,parity = poles(row,level)
    y = cos(j*pi/16)
    high,half,low = integrals(full,y,w)
    cut,missing,_ = integrals(small,y,w)
    delta,zero = cm.exp(high-cut),cm.exp(half-missing)
    # Independent trace checks use BOTH poles, both axes and both sides of |xi|=1.
    trace = cm.exp(-.6j-high-low)*(w-v)/(w-v.conjugate())/(w-w.conjugate())
    kappa = cosh(h)*sin(a)
    k = sinh(h)*cos(a)
    def shift(c0):
        return log(abs(w)*abs(c0)**2/(4*w.imag**2))/(2*kappa)
    def phase(c0,factor):
        return cm.phase(-factor*c0*cm.exp(1j*(k*shift(c0)-a/2)))
    eff = c/delta**2
    s = shift(eff)
    def aperture(d):
        g = np.tan(a/2)
        return float(5/3*(np.arctan(g*tanh(kappa*(d+12)))-np.arctan(g*tanh(kappa*(d-12)))))
    return dict(j=j,a=a,h=h,b=tanh(h),kappa=kappa,carrier=k,rate=cos(a)/cosh(h),
                gamma=pair(gamma),alpha_prime_w=pair(dw),c=pair(c),delta=pair(delta),zero=pair(zero),
                shift=s,phase=phase(eff,zero),tail_charge=-2*cm.phase(zero),
                shift_prior=shift(w*eff),phase_prior=phase(w*eff,zero),
                shift_bare=shift(c),phase_bare=phase(c,1),phase_without_zero=phase(eff,1),
                zero_offset=aperture(-s),edge_reading=aperture(-s+12),
                edge_prior=aperture(12-shift(w*eff)),root=root,parity=parity,
                trace_Q=8*a-4*half.imag-2.4,trace_derivative=abs(trace/dw-1),
                axis_error=max(full[-1],small[-1]))


def part(index,level):
    n,limit,order,near,far = LEVELS[level]
    steps = stages(n)
    g,weights = np.polynomial.legendre.leggauss(order)
    p0,p1 = panels(0,2,2*near,g,weights),panels(2,limit,(limit-2)*far,g,weights)
    full = quadrature(np.r_[p0[0],p1[0]],np.r_[p0[1],p1[1]],n,steps)
    out = []
    for row in ROWS[index::PARTS]:
        lo,weight = panels(0,sinh(row["h"]),2,g,weights)
        small = quadrature(lo,weight,n,steps)
        out.append(forecast(row,level,full,small))
    return out


if __name__=="__main__":
    import sys
    print(json.dumps(part(int(sys.argv[1]),int(sys.argv[2])),allow_nan=False))
