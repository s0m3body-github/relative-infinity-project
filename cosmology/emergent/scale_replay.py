"""An alternative finite detector calculation in a frame following the central phase."""
from math import cos, exp, log1p
import numpy as np
from numba import njit
from . import scheduled, joint_history as j, pulse_variation as p
from rip_queue.data import sha

ANGLES = dict(A=.60,B=.85,C=1.29877495384)
# source sites, matter sites, detector circumference, time refinement, damping
CASES = dict(base=(64,24,96,1,.5),coarse=(64,16,96,1,.5),fine=(64,32,96,1,.5),
             long=(64,24,192,1,.5),source=(96,24,96,1,.5),short=(32,24,96,1,.5),
             time=(64,24,96,2,.5),strong=(64,24,96,1,1.),whole=(64,24,384,1,.5))
SCALES = (8,16,32,64,128)


@njit(inline="always")
def cubic(a,b,c,d,r):
    return (-r*(r-1)*(r-2)*a/6+(r+1)*(r-1)*(r-2)*b/2-
            (r+1)*r*(r-2)*c/2+(r+1)*r*(r-1)*d/6)


@njit
def snapshot(field,s,n,ns,out,active):
    mid = len(field)//2
    z = np.empty(mid+1)
    for i in range(mid+1):
        z[i] = .5*(log1p(field[mid-i])+log1p(field[(mid+i)%(2*mid)]))
    for k in range(len(out)):
        x = k*ns/(n*s)
        i = min(int(x),mid-1)
        out[k] = exp(cubic(z[abs(i-1)],z[i],z[i+1],z[mid-abs(mid-i-2)],x-i)) if active else .9


@njit
def rk(y,tmp,k,total,m,w,D,dt):
    N = len(y)
    mid = N//2
    for stage in range(4):
        z = y if stage==0 else tmp
        a = 0 if stage==0 else 2 if stage==3 else 1
        central = m[a,0]*w
        for i in range(N):
            v = z[-i]
            rhs = -1j*(m[a,abs(i-mid)]*v-(central+v.real*v.real+v.imag*v.imag)*z[i])+D[8]*z[i]
            for l in range(1,9):
                r = i+l if i+l<N else i+l-N
                rhs += (D[8+l]-D[l-1])*z[r]+(D[8+l]+D[l-1])*z[i-l]
            k[i] = rhs
        for i in range(N):
            if stage==3:
                y[i] += dt*(total[i]+k[i])/6
            else:
                total[i] = k[i] if stage==0 else total[i]+2*k[i]
                tmp[i] = y[i]+(.5 if stage<2 else 1.)*dt*k[i]


@njit
def advance(y,s,ns,n,w,D,factor,T,source,f,pi,kap,active):
    size = len(y)
    mid = size//2
    tmp,k,total = np.empty_like(y),np.empty_like(y),np.empty_like(y)
    h = n*factor
    sub = s*h//ns
    assert sub*ns==s*h and h%4==0 and mid<=24*n*s
    dt = 1./h
    hist = np.empty((4,mid+1))
    m = np.empty((3,mid+1))
    phase = np.empty(T*s*4+1)
    carrier = np.zeros(len(phase))
    ref = np.empty((T*4+1,2),np.complex128)
    integrals = np.zeros(T*4+1)
    lo,err,tail = abs(y[mid]),0.,0.
    charge = 2*np.sum(np.abs(y)**2)/n
    phase[0] = 0.
    ctr = len(f)//2
    acc,rem = 0.,0.
    for i in range(T*ns+2):
        if i:
            j.c.kernel(source,f,pi,ns,kap,0.,1)
        if i<=T*ns and i%(ns//4)==0:
            at = i//(ns//4)
            for a in range(2):
                ref[at,a] = source[a,0,ctr]+source[a,1,ctr]
            integrals[at] = f[ctr]
        snapshot(f,s,n,ns,hist[i%4],active)
        if i<2:
            continue
        a,b,c,d = hist[abs(i-3)%4],hist[(i-2)%4],hist[(i-1)%4],hist[i%4]
        m[0,:] = b
        for it in range(sub):
            for l in range(1,3):
                r = (it+.5*l)/sub
                for pos in range(mid+1):
                    m[l,pos] = cubic(a[pos],b[pos],c[pos],d[pos],r)
            rk(y,tmp,k,total,m,w,D,dt)
            inc = dt*(m[0,0]+4*m[1,0]+m[2,0])/6-rem
            nxt = acc+inc
            rem,acc = (nxt-acc)-inc,nxt
            m[0,:] = m[2,:]
            step = (i-2)*sub+it+1
            if step%(h//4)==0:
                t = step//(h//4)
                phase[t] = -np.arctan2(y[mid].imag,y[mid].real)
                carrier[t] = acc*w
                lo = min(lo,abs(y[mid]))
            if step%(8*h)==0:
                rho = np.abs(y)**2
                err = max(err,abs(2*np.sum(rho)/n-charge))
                tail = max(tail,2*(np.sum(rho[:mid//3])+np.sum(rho[-(mid//3):]))/n)
    return phase,carrier,ref,err,tail,lo


def trace(angle,s,ns,n,L,factor,eps,T,active):
    src = j.c.initial(ns,"base","low",0.,.5)
    x = np.arange(-L*n//2,L*n//2)/n
    u = j.c.profile(x,angle,.9,1.)[0].copy()
    phase,carrier,ref,err,tail,lo = advance(u,s,ns,n,cos(angle),p.weights(n,eps),factor,T,
                                          src.z,src.phi,src.pi,src.kappa,active)
    z = np.unwrap(phase)+carrier
    if not np.all(np.isfinite(z)) or np.min(np.diff(z))<=0 or lo<1.e-6:
        raise ArithmeticError("lost central phase")
    return dict(phase=z,ref=j.h.q.phase_trace(ref),charge=err,tail=tail,minimum=lo)


def trial(key):
    letter,num,tag = key.split("_")
    s = int(num)
    z = trace(ANGLES[letter],s,*CASES[tag],240,1)
    ref = z.pop("ref")
    phase = z.pop("phase")
    t0 = np.arange(961)/4
    edges = j.spatial.edges(ref,t0)
    t = np.arange(len(phase))/4
    values = np.interp(edges*s,t,phase)
    coarse = np.interp(edges*s,t[::2],phase[::2])
    if letter=="A":
        z["echo"] = j.h.events(t,np.stack([phase,phase]),t0,ref,s,48*s)
        del z["echo"]["clock14"]
    return dict(**z,times=edges.tolist(),values=values.tolist(),half=coarse.tolist())


def compare(a,b):
    x,y = np.array(a),np.array(b)
    return dict(rms=float(np.mean((x-y)**2)**.5),maximum=float(max(abs(x-y))),
                reversed=np.flatnonzero(x*y<0).tolist())


def timing(a,v,s):
    """Conditional ppm error in the ratio from shifting the second clock's two endpoints."""
    x,y = np.asarray(a["times"]),np.asarray(v["times"])
    if x.shape!=y.shape or np.any(np.diff(x)<=0) or np.any(np.diff(y)<=0):
        raise ValueError("different source")
    delta = abs(x-y)
    if not np.all(np.isfinite(delta)) or max(delta)>1.e-10:
        raise ValueError("different source")
    # Keep both raw increments. Assume the interpolated phase slope is <= 2 per time unit.
    dv = np.diff(v["values"])
    rel = 2*s*(delta[1:]+delta[:-1])/dv
    r = dv/np.diff(a["values"])
    if np.min(r)<=0 or min(dv)<=0 or max(rel)>=1:
        raise ValueError("indeterminate time alignment")
    bound = abs(r/r[0])*(rel+rel[0])/(1-rel[0])
    return float(max(delta)),float(1.e6*max(bound))


def reduce(rows,flags):
    out = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        if v["charge"]>1.e-6 or v["tail"]>1.e-5:
            flags.append(key+" charge or tail")
        letter,num,tag = key.split("_")
        if letter=="A":
            continue
        a = rows.get("A_"+num+"_"+tag,{})
        if "values" not in a:
            continue
        shift,bound = timing(a,v,int(num))
        def ratio(k):
            r = np.diff(v[k])/np.diff(a[k])
            return (r/r[0]-1)*1.e6
        s = int(num)
        y = ratio("values")
        scaled = y*s**(2 if letter=="B" else 4)
        out.setdefault(letter,{}).setdefault(num,{})[tag] = dict(
            ppm=y.tolist(),rms=float(np.mean(y*y)**.5),scaled=scaled.tolist(),time_shift=shift,time_bound=bound,
            sample=compare(y,ratio("half")),echo=a["echo"])
    forecast = {32:.1135,64:.0284,128:.00709}
    for letter,series in out.items():
        for num,cases in series.items():
            s = int(num)
            base = cases.get("base")
            if not base:
                flags.append(letter+num+" no base")
                continue
            base["controls"] = {k:compare(v["ppm"],base["ppm"]) for k,v in cases.items() if k!="base"}
            if s>=32 and "16" in series and "base" in series["16"]:
                base["prediction"] = (forecast[s] if letter=="B" else series["16"]["base"]["rms"]*(16/s)**4)
            for tag,r in cases.items():
                prev = series.get(str(s//2),{}).get(tag)
                if prev:
                    r["change"] = compare(r["scaled"],prev["scaled"])
                    if r["rms"]:
                        r["factor"] = prev["rms"]/r["rms"]
    return dict(series=out)


if __name__=="__main__":
    scheduled.study("scale-replay","scale_replay",
        {k:sha(scheduled.AREA/k) for k in ("scale_forecast.md","joint_history.py","pulse_variation.py",
                                         "carrier.py","spatial_history.py","slow_history.py")},trial,reduce)
