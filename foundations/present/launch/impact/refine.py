"""An alternative integrator coupled to the project's original ray sampler."""
from pathlib import Path
from math import atan2, cos, sin, hypot
import tempfile
import numpy as np
from ..shape import witnessed
from ..radar import fit, samples
from .assess import binary, residual, decide

LEVELS = (.1,.075,.05)


def signed_fit(records, start, end):
    original = fit(records,start,end)
    if not original:
        return None
    centre = (start+end)/2
    phases = {}
    for key, track in samples(records,start,end).items():
        t, x, phase, _ = np.asarray(sorted(track)).T
        p = np.unwrap(phase)
        phases[key] = np.linalg.lstsq(np.stack([np.ones_like(t),t-centre],axis=1),
                                     p,rcond=None)[0][0]
    gaps = [phases[s,1]-phases[s,-1] for s in (-1,1)]
    c, s = sum(map(cos,gaps)), sum(map(sin,gaps))
    if hypot(c,s)<1.9:
        return None
    delta = atan2(s,c)
    v,w,rate = (original[k] for k in ("v","width","rate"))
    if abs(v)>=1:
        return None
    return dict(v=v,width=w,omega=rate,delta=delta,residual=residual(v,w,rate,delta),
                x=original["x"],count=original["count"])


def panels(f,n,last):
    readings = []
    for level in LEVELS:
        echoes = []
        for j in range(1,len(f)):
            echoes.extend(witnessed(f[j-1],f[j],level,last-len(f)+1+j,n))
        readings.append(signed_fit(echoes,last/n-32,last/n))
    return readings


def verdict(p):
    return decide([tuple(r[k] for k in ("v","width","omega","delta")) if r else None for r in p])


def polynomial(series,u):
    a,b,c,d = series
    return b+u*((-2*a-3*b+6*c-d)/6+u*((a-2*b+c)/2+u*(d-3*c+3*b-a)/6))


def contour(f,n):
    bits = abs(f)**2 >= .1
    if not np.all(np.count_nonzero(bits[:,1:] != bits[:,:-1],axis=1)==2):
        raise ValueError("ambiguous crossings")
    i,j = np.nonzero(bits[:,1:] != bits[:,:-1])
    if j.min()<1 or j.max()+2>=f.shape[1]:
        raise ValueError("incomplete stencil")
    p = [f[i,j+k] for k in (-1,0,1,2)]
    lo, hi = np.zeros(len(j)),np.ones(len(j))
    for _ in range(44):
        u=(lo+hi)/2
        before=(abs(polynomial(p,u))**2>=.1)==bits[i,j]
        lo,hi=np.where(before,u,lo),np.where(before,hi,u)
    u=(lo+hi)/2
    x=((j-f.shape[1]//2+u)/n).reshape(-1,2)
    a=np.angle(polynomial(p,u)).reshape(-1,2)
    a=np.unwrap(np.unwrap(a,axis=1),axis=0)
    return x,a


def motion(x,a,n):
    t = np.arange(len(a))/n
    t -= t.mean()
    return [float((t@v.mean(axis=1))/(t@t)) for v in (x,a)]


def impacts(x,a,n):
    shots=[]
    for t in range(4,25):
        start=t*n
        centre=x[start].mean()
        delay,phase=[],[]
        for j,sign in enumerate((-1,1)):
            sep=sign*(x[start:,j]-centre)-np.arange(len(x)-start)/n
            k=int(np.flatnonzero(sep<=0)[0])-1
            q=start+k
            lo,hi=0.,1.
            for _ in range(43):
                u=(lo+hi)/2
                d=sign*(polynomial(x[q-1:q+3,j],u)-centre)-(k+u)/n
                if d>0:
                    lo=u
                else:
                    hi=u
            delay.append((k+u)/n)
            phase.append(float(polynomial(a[q-1:q+3,j],u)))
        shots.append([80+t,*delay,float(a[start,1]-a[start,0]), phase[1]-phase[0]])
    return shots


def window(f,p,n,sign,last):
    optics=panels(f,n,last)
    z=f[1:]
    # Sixth order first derivative followed by trapezoidal integration over the aperture.
    dx=sum(coeff*(np.roll(z,-j,axis=1)-np.roll(z,j,axis=1))
           for j,coeff in [(1,45),(2,-9),(3,1)])*(n/60)
    density=-(p[1:].conj()*dx).real
    cut={}
    for radius in (8,12,16):
        mid=f.shape[1]//2-sign*11*n//4
        b=density[:,mid-radius*n:mid+radius*n+1]
        mom=(b.sum(axis=1)-.5*(b[:,0]+b[:,-1]))/n
        cut[str(radius)]=[float(mom.min()),float(mom.max()),
                          float((mom[1:]+mom[:-1]).mean()/2)]
    return dict(fits=optics,momenta=cut,decision=verdict(optics))


def single(x,a,d,n):
    sl=slice((d+80)*n,(d+112)*n+1)
    shots=impacts(x[sl],a[sl],n)
    v,omega=motion(x[sl],a[sl],n)
    # Decimate the common centre and its mean edge phase only for the separate
    # reduced transponder experiment. The flash uses the original time step.
    history=np.column_stack([x.mean(axis=1),a.mean(axis=1)])[::n//16]
    return dict(v=v,omega=omega,shots=shots,rms=float(np.mean(np.array(shots)[:,-1]**2)**.5),
                gap=float(np.mean([b-a for _,a,b,_,_ in shots])),
                offset=float(np.mean([s[-2] for s in shots])),
                path=history.tolist())


def compute(n,d,kind,sign,extra):
    train = kind=="train"
    Path("build/impact").mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir="build/impact") as folder:
        path=Path(folder).resolve()/"samples.bin"
        binary("refine.cpp",[n,d,sign,int(train),extra,path])
        span=(24 if train else 48)*n+1
        table=np.fromfile(path,dtype=np.float64).reshape(-1,1+span*(2 if train else 4))
        end=round((d+208)*n)
        if len(table)!=(end+1 if train else 32*n+2) or not np.isfinite(table).all():
            raise ValueError("frame count or field")
        f=table[:,1:1+span]+1j*table[:,1+span:1+2*span]
        if train:
            x,a=contour(f,n)
            return single(x+table[:,:1],a,int(d),n)
        p=table[:,1+2*span:1+3*span]+1j*table[:,1+3*span:]
        return window(f,p,n,sign,end)
