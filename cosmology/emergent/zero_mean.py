"""Zero initial displacement and the averaged equation of the reciprocal scalar."""
from math import cos,sin,exp
import numpy as np
from numba import njit
from . import scheduled,log_release as r,log_dressing as d,carrier as c
from rip_queue.data import sha

TYPES = dict(AB=d.TYPES["AB"],AC=d.TYPES["AC"],centre=(.6,.85,.75),far=(.6,.85,.75))
SPEED = dict(old=.5,one=1.)  # squared


def prepare(pair,case,L,n,speed):
    cs2 = SPEED[speed]
    w = np.sqrt(cs2)*d.MU
    g = cs2*d.ALPHA if case in ("B","D","rest","ready") else 0.
    if case in ("rest","ready"):
        z,h,p,_,_ = r.prepare(pair,L//48,"A",n,"quiet" if case=="rest" else "ready")
        # At L > 48 the original routine changes mu. Never reuse that preparation here.
        if L!=48:
            raise ValueError("use the fixed-range equilibrium")
        return z,h,p,g,w,cs2
    x = np.arange(-L*n//2,L*n//2)/n
    b = 0. if case in ("A","B") else r.OFFSET
    h = np.full_like(x,b)
    z = np.stack([c.profile(x,a,exp(b),1.) for a in TYPES[pair]])
    if pair=="far":
        z[2] = np.roll(z[2],len(x)//2,axis=1)
    return z,h,np.zeros_like(h),g,w,cs2


@njit
def update(z,h,p,n,g,w,cs2,count):
    direction = 1 if count>0 else -1
    dt = direction/n
    b = dt/2
    N = len(h)
    tmp = np.empty_like(z)
    for _ in range(abs(count)):
        for side in range(2):
            for i in range(N):
                rgt = i+direction
                left = i-direction
                if rgt==N:
                    rgt = 0
                if left==N:
                    left = 0
                m = exp(h[i])
                co,si = cos(b*m),complex(0.,-sin(b*m))
                mix = 0.
                for j in range(len(z)):
                    if side==0:
                        u,v,_x = c.phase(z[j,0,i],z[j,1,i],b)
                        u,v,rho = c.change(u,v,co,si)
                        tmp[j,0,rgt],tmp[j,1,left] = u,v
                    else:
                        u,v,rho = c.change(tmp[j,0,i],tmp[j,1,i],co,si)
                        u,v,_x = c.phase(u,v,b)
                        z[j,0,i],z[j,1,i] = u,v
                    mix += rho
                p[i] -= b*g*m*mix
            if side==0:
                for stage in range(3):
                    half = b if stage==1 else b/2
                    for i in range(N):
                        j = i+1 if i+1<N else 0
                        p[i] += half*(cs2*n*n*(h[i-1]+h[j]-2*h[i])-w*w*h[i])
                    if stage<2:
                        for i in range(N):
                            h[i] += b*p[i]


def observation(pair,case,L,n,speed):
    z,h,p,g,w,cs2 = prepare(pair,case,L,n,speed)
    rho = 2*np.real(np.sum(z[:,0].conj()*z[:,1],axis=0))
    force = -w*w*h-g*np.exp(h)*rho
    exact = -w*w*h[0]-4*g*exp(h[0])*sum(sin(a) for a in TYPES[pair])/L
    update(z,h,p,n,g,w,cs2,1)
    return dict(observed=float(n*p.mean()),predicted=float(force.mean()),line_limit=float(exact),
                core=float(force[len(h)//2]),mean=float(h.mean()),charge=float(np.sum(abs(z)**2)/n))


def trial(key):
    speed,pair,l,num = key.split("_")
    return {case:observation(pair,case,int(l),int(num),speed) for case in "ABCD"}


def reduce(rows,flags):
    out = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        if not (v["A"]["observed"]==0 and v["B"]["observed"]<0):
            flags.append(key+" sign")
        out[key] = dict(matter=v["B"]["observed"]-v["A"]["observed"],
              interaction=v["D"]["observed"]-v["C"]["observed"]-v["B"]["observed"]+v["A"]["observed"],
              error=max(abs(u["observed"]-u["predicted"]) for u in v.values()))
    return dict(contrast=out)


if __name__=="__main__":
    scheduled.study("zero-mean","zero_mean",
        {k:sha(scheduled.AREA/k) for k in ("common_scale_forecast.md","log_release.py","log_dressing.py","carrier.py")},
        trial,reduce)
