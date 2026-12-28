"""Cross the two speeds in the phase cancellation, including in-flight probes."""
from itertools import product
from math import sqrt
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .assess import HERE as D, binary
from .refine import polynomial, motion

FILES=[*(D/f for f in ("__init__.py","assess.py","refine.py","review/launch_check.cpp",
                       "speed-plan.md","speed-push.json","speed.cpp","test_speed.py","check.json")),
         D.parent/"radar.py",D.parent/"shape.py",
         f"rip_queue/studies/present-speed.json", f"rip_queue/recipes/present-speed-run.json",
         f"rip_queue/recipes/present-speed-score.json"]
PARTS=["tests",*(f"{n}_{d}_{q}" for n,d,q in product((16,32,64),(56,112,224,448),(9,10)))]


def model(v,w,rate,u,s):
    return rate*v*w*(1/(s*s-v*v)-1/(u*u-v*v))


def identify(v,w,rate,s,gap):
    if abs(v)<1e-10 or abs(v)>=s or w*rate<=0:
        return None
    inv=1/(s*s-v*v)-gap/(rate*v*w)
    return sqrt(v*v+1/inv) if inv>0 else None


def flash(x,a,n,time,s):
    start=time*n
    centre=x[start].mean()
    hits=[]
    for j,sign in enumerate((-1,1)):
        track=x[start:start+7*n,j]
        gap=sign*(track-centre)-np.arange(len(track))*s/n
        indices=np.flatnonzero(gap<=0)
        if not len(indices):
            return None
        k=int(indices[0])-1
        q=k+start
        if not np.isfinite(a[start:q+3]).all():
            return None
        lo,hi=0.,1.
        for _ in range(44):
            b=(lo+hi)/2
            if sign*(polynomial(x[q-1:q+3,j],b)-centre)>s*(k+b)/n:
                lo=b
            else:
                hi=b
        hits.append(((k+b)/n,polynomial(a[q-1:q+3,j],b)))
    return [time,hits[1][0]-hits[0][0],float(a[start,1]-a[start,0]),float(hits[1][1]-hits[0][1])]


def edges(table,n):
    bad=table[:,0]!=2
    z=table[:,1:].reshape(-1,2,9)
    p=(z[:,:,1::2]+1j*z[:,:,2::2]).transpose(2,0,1)
    lo,hi=np.zeros(z.shape[:2]),np.ones(z.shape[:2])
    for _ in range(42):
        r=(lo+hi)/2
        initial=(abs(polynomial(p,r))**2>=.1)==(abs(p[1])**2>=.1)
        lo,hi=np.where(initial,r,lo),np.where(initial,hi,r)
    x=z[:,:,0]+r/n
    angle=np.unwrap(np.unwrap(np.angle(polynomial(p,r)),axis=1),axis=0)
    angle[bad]=np.nan
    return x,angle


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_speed")
    n,d,q=map(int,part.split("_"))
    u=q/10
    raw=np.fromstring(binary("speed.cpp",[n,d,u]),sep=" ").reshape(-1,19)
    if len(raw)!=(d+112)*n+1:
        raise ValueError("incomplete trajectory")
    x,a=edges(raw,n)
    sl=slice((d+80)*n,None)
    if not np.isfinite(a[sl]).all():
        return dict(flags=["no late contour"])
    v,rate=motion(x[sl],a[sl],n)
    w=float((x[sl,1]-x[sl,0]).mean())
    result={}
    flags=[]
    for s in (.9,1.):
        shots=[flash(x,a,n,t,s) for t in range(d+84,d+105)]
        if None in shots:
            flags.append("missing ray")
            continue
        gaps=np.array([r[-1] for r in shots])
        mean=float(gaps.mean())
        rms=float(np.sqrt((gaps**2).mean()))
        inferred=identify(v,w,rate,s,mean)
        error=mean-model(v,w,rate,u,s)
        if d==448 and n>=32:
            if inferred is None or abs(inferred-u)>=.005 or abs(error)>=.01:
                flags.append(["material",s])
            if (u==s and rms>=.005) or (u!=s and mean*np.sign(u-s)<=.1):
                flags.append(["sign",s])
        stages=[flash(x,a,n,20+j*d//8,s) for j in range(9)]
        result[str(s)]=dict(stages=stages,shots=shots,rms=rms,mean=mean,inferred=inferred,error=error)
    return dict(v=v,width=w,omega=rate,missing=int((raw[:,0]!=2).sum()),signals=result,flags=flags)


def review(rows):
    import json
    check=json.loads((D/"check.json").read_text())["results"]
    known=[]
    for d,n in product((56,448),(16,32,64)):
        old=check[f"cubic_2_{n}_{d}"]
        new=rows[f"{n}_{d}_10"]
        known.extend([abs(old["v"]-new["v"]),abs(old["rms"]-new["signals"]["1.0"]["rms"])])
    return dict(tests=rows["tests"]["tests"],known=max(known),
                flags=[] if max(known)<1e-8 else ["replay"])


if __name__=="__main__":
    run("present-speed",PARTS,FILES,evaluate,review)
