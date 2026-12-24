"""An imposed null scale on a complete moving scalar and two co-centred clocks."""
from functools import lru_cache
from math import cos,sin,exp,pi
from numba import njit
import numpy as np
from rip_queue.data import sha
from . import scheduled, common_probe as b, carrier as c, null_clocks as orig

L = 96
K = 2*pi/L


@lru_cache(None)
def starting(typ,load,amp):
    circumference = L*orig.iv(0,amp)
    j,y,h,*_ = b.d.profile(b.TYPES[typ],1.,load*b.d.MU,0.,192,circumference)
    return j,j.split(y),h


def state(typ,load,n,t,amp):
    j,(A,B,w),field = starting(typ,load,amp)
    x = np.arange(-L*n//2,L*n//2)/n
    U,V = orig.primitive(t+x,amp,K),orig.primitive(t-x,amp,K)
    X,T = (U-V)/2,(U+V)/2
    arg = 2*np.log1p(abs(X)/4)/np.log1p(j.H/4)-1
    def read(u):
        a = np.fft.rfft(np.r_[u[::-1],u[1:-1]]).real/(len(u)-1)
        a[[0,-1]] *= .5
        return np.polynomial.chebyshev.chebval(arg,a)
    u = np.stack([read(a)+1j*np.sign(X)*read(v) for a,v in zip(A,B)])
    spin = np.stack((u,u.conj()),axis=1)
    spin *= np.exp(-1j*w[:,None,None]*T)
    spin *= np.exp(.5*amp*np.cos(K*np.array([t-x,t+x])))
    return x,spin,read(field),w


@njit
def steps(z,h,p,space,taps,n,g,c2,power,nu,first,total):
    N = len(h)
    dt = 1./n
    b = .5*dt
    tmp = np.empty_like(z)
    for it in range(first,first+total):
        for side in range(2):
            time = (it+side)*dt
            mag = cos(nu*time)
            for i in range(N):
                r = i+1 if i+1<N else 0
                m = exp(h[i]+space[i]*mag)
                co,si = cos(b*m),complex(0.,-sin(b*m))
                mix = 0.
                for j in range(2):
                    if side==0:
                        u,v,_x = c.phase(z[j,0,i],z[j,1,i],b)
                        u,v,rho = c.change(u,v,co,si)
                        tmp[j,0,r],tmp[j,1,i-1] = u,v
                    else:
                        u,v,rho = c.change(tmp[j,0,i],tmp[j,1,i],co,si)
                        u,v,_x = c.phase(u,v,b)
                        z[j,0,i],z[j,1,i] = u,v
                    mix += rho
                p[i] -= b*g*m*mix
            if side==0:
                for j in range(3):
                    half = b if j==1 else b/2
                    level = power*cos(nu*(time+j*b))
                    for i in range(N):
                        r = i+1 if i+1<N else 0
                        p[i] += half*c2*(n*n*(h[i-1]+h[r]-2*h[i])
                                        -(pi/96)**2*exp(space[i]*level)*h[i])
                    if j<2:
                        for i in range(N):
                            h[i] += b*p[i]
        if (it+1)%(n//4)==0:
            for j in range(2):
                taps[(it+1)//(n//4),j] = z[j,0,N//2]+z[j,1,N//2]


def trial(key):
    typ,mode,kind,sign,n = key.split("_")
    load,n = b.LOADS[kind],int(n)
    amp = int(sign)*.2
    c2 = .5 if mode=="slow" else 1.
    nu = 2*K if mode=="detuned" else K
    power = 0 if mode=="old" else 2
    x,z,h,w = state(typ,load,n,0.,amp)
    p = np.zeros_like(h)
    times = np.arange(L*4+1)/4
    taps = np.empty((len(times),2),complex)
    taps[0] = z[:,:,len(h)//2].sum(axis=1)
    scalar,field = [],[]
    for i in range(8):
        steps(z,h,p,amp*np.cos(K*x),taps,n,c2*load*b.d.MU,c2,power,nu,i*L*n//8,L*n//8)
        _,expected,f,_ = state(typ,load,n,(i+1)*L/8,amp)
        scalar.append(float(max(abs(f-h))))
        field.append(float(np.linalg.norm(z-expected)/np.linalg.norm(expected)))
    phase = orig.h.q.phase_trace(taps)/w[:,None]
    rate = np.diff(phase,axis=1)*4
    reference = 4*np.diff(orig.primitive(times,amp,K))
    gap = rate[1]-rate[0]
    return dict(gap=gap.tolist(),phase_error=float(np.max(abs(phase-orig.primitive(times,amp,K)))),
                common=float(np.max(abs(rate-reference))),peak=float(max(abs(gap))),
                scalar=scalar,field=field,amplitude=float(max(abs(rate[0]-1))),
                charge=float(max(abs(np.sum(abs(z)**2,axis=(1,2))/n-4*np.array(b.TYPES[typ])))))


def reduce(rows,flags):
    out = {}
    for key,v in rows.items():
        group,n = key.rsplit("_",1)
        if "lost" in v:
            continue
        if v["charge"]>1.e-8:
            flags.append(key+" charge")
        out.setdefault(group,{})[n] = v
    result = {}
    for k,panel in out.items():
        if len(panel)!=3:
            flags.append(k+" incomplete")
            continue
        a,m,f = [np.array(panel[n]["gap"]) for n in ("24","48","96")]
        first,last = (4*m-a)/3,(4*f-m)/3
        result[k] = dict(raw=[panel[i]["peak"] for i in ("24","48","96")],
                scalar=[max(panel[i]["scalar"]) for i in ("24","48","96")],
                field=[max(panel[i]["field"]) for i in ("24","48","96")],
                common=[panel[i]["common"] for i in ("24","48","96")],
                extrapolated=float(max(abs(last))),change=float(max(abs(first-last))),
                modulation=panel["96"]["amplitude"])
    return dict(series=result)


if __name__=="__main__":
    scheduled.study("reciprocal-null","reciprocal_null",{k:sha(scheduled.AREA/k) for k in (
        "common_scale_forecast.md","common_probe.py","null_clocks.py","log_dressing.py","carrier.py")},trial,reduce)
