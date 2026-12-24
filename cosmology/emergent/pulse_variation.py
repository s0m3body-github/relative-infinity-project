"""Clock variations in the bare continuum equations about the unperturbed profile."""
import json
from math import comb, sin, cos, pi
import numpy as np
from numba import njit
from rip_queue.data import sha
from . import scheduled, pulse_duration as p

PRIOR = scheduled.AREA / "pulse_duration_results.json"


def weights(n,strength=.5):
    d = [n*(-1)**(j+1)*comb(16,8-j)/(j*comb(16,8)) for j in range(1,9)]
    ko = [-strength*n*(-1)**j*comb(16,8-j)/2**16 for j in range(9)]
    return np.array(d+ko)


@njit(inline="always")
def reaction(u,v,a,b,c,d,w,f):
    norm = v.real**2+v.imag**2
    mix = 2*(v.real*b.real+v.imag*b.imag)
    second = 2*(v.real*d.real+v.imag*d.imag)+b.real**2+b.imag**2
    return (-1j*(b-(w+norm)*a-mix*u+f*(v-w*u)),
            -1j*(d-(w+norm)*c-second*u-mix*a+f*(b-w*a)))


@njit
def rhs(u,y,w,f,D,out):
    N = len(u)
    for i in range(N):
        j = N-i if i else 0
        a,b = reaction(u[i],u[j],y[0,i],y[0,j],y[1,i],y[1,j],w,f)
        a += D[8]*y[0,i]
        b += D[8]*y[1,i]
        for k in range(1,9):
            l = i-k
            r = i+k
            if r>=N:
                r -= N
            a -= D[k-1]*(y[0,r]-y[0,l])
            b -= D[k-1]*(y[1,r]-y[1,l])
            a += D[8+k]*(y[0,r]+y[0,l])
            b += D[8+k]*(y[1,r]+y[1,l])
        out[0,i],out[1,i] = a,b


@njit(inline="always")
def pulse(t,wave):
    if t>=1:
        return 0.
    return sin(pi*t)**2*(cos(4*pi*t) if wave else 1.)


@njit(inline="always")
def phase(u,a,b,w):
    r = a/u
    return -r.imag/w,-(b/u-.5*r*r).imag/w


@njit
def evolve(u,w,T,wave,n,factor,late,D):
    N = len(u)
    mid = N//2
    m = n*factor
    y = np.zeros((2,N),np.complex128)
    z,k,total = np.empty_like(y),np.empty_like(y),np.empty_like(y)
    readings = np.empty((3,late+1))
    checks = np.zeros(2)
    for j in range((T+late)*m+1):
        rhs(u,y,w,pulse(j/(T*m),wave),D,k)
        if j%m==0 and j>=T*m:
            r = j//m-T
            readings[0,r],readings[1,r] = phase(u[mid],y[0,mid],y[1,mid],w)
            readings[2,r] = -(k[0,mid]/u[mid]).imag/w
            if r==0 or r==late:
                first,second = 0.,0.
                for i in range(N):
                    first += 2*(u[i].conjugate()*y[0,i]).real
                    second += (2*(u[i].conjugate()*y[1,i]).real+abs(y[0,i])**2)
                checks[0] = max(checks[0],abs(2*first/n))
                checks[1] = max(checks[1],abs(2*second/n))
            if r==late:
                break
        for stage in range(3):
            dt = (.5 if stage<2 else 1.)/m
            for b in range(2):
                for i in range(N):
                    total[b,i] = k[b,i] if stage==0 else total[b,i]+2*k[b,i]
                    z[b,i] = y[b,i]+dt*k[b,i]
            rhs(u,z,w,pulse((j+dt*m)/(T*m),wave),D,k)
        for b in range(2):
            for i in range(N):
                y[b,i] += (total[b,i]+k[b,i])/(6*m)
    return readings,checks


def pair(T,shape,L,n,factor,late=512,strength=.5):
    x = np.arange(-L*n//2,L*n//2)/n
    active = abs(x)<=200
    clocks,checks = [],[]
    for a in p.m.p.BASE:
        u = np.zeros(len(x),complex)
        u[active] = p.c.profile(x[active],a,1.,1.)[0]
        v,c = evolve(u,np.cos(a),T,shape=="wave",n,factor,late,weights(n,strength))
        clocks.append(v)
        checks.append(c.tolist())
    diff = clocks[0]-clocks[1]
    return np.stack((1.e-3*diff[0],1.e-6*diff[1])),1.e-6*diff[2],checks


def trial(key):
    shape,T,L,n,factor,code = key.split("_")
    T = int(T)
    (odd,even),slope,checks = pair(T,shape,int(L),int(n),int(factor),strength=int(code)/2)
    if not np.all(np.isfinite(checks)) or np.max(checks)>1.e-3:
        raise ArithmeticError("charge variation above 0.001 before amplitude scaling")
    carrier = even-(T/2 if shape=="hump" else 0.)*slope
    def series(v):
        return dict(cut=float(v[0]),at128=float(v[128]),at256=float(v[256]),end=float(v[512]),
                    mean=float(np.mean(.5*(v[256:-1]+v[257:]))),
                    slope=float((v[512]-v[256])/256),span=float(np.ptp(v[256:])))
    return dict(odd=series(odd),even=series(even),carrier=series(carrier),
                checks=checks,trace=even[::16].tolist())


def reduce(rows,flags):
    old = json.loads(PRIOR.read_bytes())
    out = {}
    if old["flags"]:
        flags.append("original sweep flags")
    for shape in p.J:
        series = out[shape] = {}
        for T in p.DURATIONS:
            def data(L=384,n=8,factor=1,code=1):
                return rows[f"{shape}_{T}_{L}_{n}_{factor}_{code}"]
            source = old["series"]["passive_"+shape][str(T)]
            target = source["derivative"]
            controls = dict(coarse=data(n=6),fine=data(n=12),half=data(factor=2),
                            long=data(L=2176),strong=data(code=2))
            coarse = data()
            if "lost" in coarse or any("lost" in x for x in controls.values()):
                continue
            def values(k):
                def metric(v):
                    return v["even"][k]
                return dict(short=metric(controls["fine"]),baseline=metric(coarse),
                            long=metric(controls["long"]),long_ratio=metric(controls["long"])/target,
                            fine_ratio=metric(controls["fine"])/target,
                            carrier_long=controls["long"]["carrier"][k],
                            **{name+"_change":abs(metric(x)-metric(coarse)) for name,x in controls.items()})
            series[str(T)] = dict(prediction=target,original=source["cut"],
                original_mesh=source["cut_change"],old_end=source["end"],
                odd=data(n=12)["odd"]["cut"],charge=max(np.max(x["checks"]) for x in [coarse,*controls.values()]),
                **{k:values(k) for k in ("cut","end","mean","slope","span")})
    return dict(series=out)


if __name__=="__main__":
    scheduled.study("pulse-resolution","pulse_variation",
        {**p.q.SOURCES,"duration":sha(PRIOR),**{k:sha(scheduled.AREA/k) for k in (
            "moment_forecast.md","pulse_duration.py","closed_pulse.py","derivative_forecast.md")}},
        trial,reduce)
