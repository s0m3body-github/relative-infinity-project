"""Vary the common preparation, instrument and drive without changing the interaction."""
import json
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import stream as s

AREA=s.AREA
RECIPE="observability-receiver-run"
CASES={k:(a,2.,.04,0.) for k,a in (("base",.85),("low",.60),("high",1.3),
        ("minus",.849),("plus",.851),("lower",.84),("higher",.86))}
CASES.update(short=(.85,1.,.04,0.),long=(.85,4.,.04,0.),
             weak=(.85,2.,.02,0.),strong=(.85,2.,.08,0.),
             chirp=(.85,2.,.04,.01),lag=(.85,2.,.04,-.01))
OBS=("X","X1","X2","X4","X8","y","left","right","window")


def prepare(case,j,sign,n,box):
    a,L,drive,phase=CASES[case]
    x=np.arange(-box*n,box*n)/n
    p=j/8
    u=np.sin(a)/np.cosh(x*np.sin(a)-.5j*a)
    c=p+1j*np.sqrt(p*(1-p))
    z=np.stack([u*(1-c),u.conj()*(1-c),u*c,u.conj()*c],axis=1)
    if phase:
        z*=np.exp(1j*phase*np.exp(-.5*x*x))[:,None]
    return x,z,1+sign*drive*np.tanh(x/L),np.cos(a)


def integral(f):
    return (f[0]+f[-1]+4*f[1:-1:2].sum()+2*f[2:-1:2].sum())/3


def source(z,r,m):
    a,b,c,d=z.T
    i,j,k,l=r.T
    return 1j*((j+l)*(a+c)+(i+k)*(b+d)+(k-l)*(c-d)/3-m*(a+b+c+d))


def observe(x,z,m,w,n):
    r=z.real*z.real+z.imag*z.imag
    rho=r.sum(axis=1)
    q=rho.sum()
    i=len(x)//2
    data=[np.sum(x*rho)/q]
    for width in (1,2,4,8):
        sl=slice(i-width*n,i+width*n+1)
        data.append(integral(x[sl]*rho[sl])/integral(rho[sl]))
    indices=np.array([i,i-n//2,i+n//2])
    tap=z[indices].sum(axis=1)
    diff=sum(f*(z[indices+j]-z[indices-j]) for j,f in ((1,.75),(2,-.15),(3,1/60)))*n
    dt=source(z[indices],r[indices],m[indices])+diff@np.array([-1,1,-1,1])
    data.extend(-(dt/tap).imag/w)
    sl=slice(i-n//4,i+n//4+1)
    val=integral(z[sl].sum(axis=1))/n
    flow=(z[sl][-1]-z[sl][0])@np.array([-1,1,-1,1])
    slope=flow+integral(source(z[sl],r[sl],m[sl]))/n
    data.append(-(slope/val).imag/w)
    return data,np.abs(np.r_[tap,val]),q/n


def run(key):
    case,side,grid=key.split("_")
    n=int(grid[1:])
    order=int(grid[0]=="b")
    data=[]
    drift=0.
    gate=1.
    for j in range(9):
        x,z,m,w=prepare(case,j,1 if side=="p" else -1,n,48 if grid[0]=="w" else 32)
        state=[]
        for t in range(65):
            if t:
                s.evolve(z,m,n,n//64,order,1/3)
            row,amps,q=observe(x,z,m,w,n)
            if t==0:
                initial=amps
            gate=min(gate,float(np.min(amps/initial)))
            drift=max(drift,float(abs(q-4*CASES[case][0])))
            state.append(row)
        data.append(state)
    if not np.isfinite(data).all() or not np.isfinite(gate+drift):
        raise ArithmeticError("nonfinite reading")
    return dict(samples=data,tap=gate,drift=drift,rest=float(w))


def score(rows,case,flags):
    data={k.split("_")[-1]:np.asarray(v["samples"]) for k,v in rows.items()
          if k.startswith(case+"_") and "samples" in v and v["tap"]>=.1 and v["drift"]<=1.e-8}
    if len(data)!=6:
        flags.append(case+" signal, power or data")
        return {}
    a,b,c,d=(data["a"+str(n)] for n in (256,512,1024,2048))
    # Reverse ordering has a single grid. Compare raw same-grid differences conservatively.
    out={}
    for i,name in enumerate(OBS):
        eps=1.e-6 if i<5 else 1.e-4
        def contrasts(x):
            return x[:,:,i]-x[:1,:,i]
        u,v,w,z=map(contrasts,(a,b,c,d))
        ref=s.limit(w,z)
        prev=s.limit(v,w)
        coarse=s.limit(u,v)
        changes=[float(np.max(abs(l-h))) for l,h in ((prev,coarse),(ref,prev))]
        order=float(np.max(abs(contrasts(data["b1024"])-w)))
        box=float(np.max(abs(contrasts(data["w512"])-v)))
        tol=4*max(changes[1],order,box)+2.e-12
        gaps=np.ptp(ref,axis=0)
        edge=abs(ref[-1])
        def first(bound):
            hit=np.flatnonzero(gaps>bound)
            return int(hit[0]) if len(hit) else None
        good=changes[1]<changes[0] or max(changes)<=2e-12
        lo=s.labels(ref,eps+tol)
        hi=s.labels(ref,eps-tol) if eps>tol else 9
        if not good or lo!=hi:
            flags.append(case+" "+name+" unresolved")
        out[name]=dict(maximum=float(max(gaps)),endpoint=float(max(edge)),allowance=tol,
          lower=lo,upper=hi,labels=lo if good and lo==hi else None,nominal=s.labels(ref,eps),
          first_possible=first(2*(eps-tol)) if good else None,
          first_certain=first(2*(eps+tol)) if good else None,changes=changes,order=order,
          box=box,converged=good,final=ref[:,-1].tolist())
    return out


if __name__=="__main__":
    path=AREA.parents[2]/"rip_queue"/"recipes"/(RECIPE+".json")
    grid=dict(part=json.loads(path.read_bytes())["parameters"]["part"]["choices"])
    sources={**{k:sha(AREA/k) for k in ("receiver.md","receiver.py","test_receiver.py",
          "stream.py","hidden-state.md","forecast.md")},"recipe":sha(path)}
    if len(sys.argv)>1:
        key=sys.argv[1]
        try:
            row=run(key)
            json.dumps(row,allow_nan=False)
        except (ValueError,ArithmeticError) as err:
            row=dict(lost=str(err))
        evidence("reading",dict(parameters=dict(part=key),sources=sources,row=row))
        verdict("gap" if "lost" in row or row["tap"]<.1 or row["drift"]>1e-8 else "diagnostic")
    else:
        jobs,inputs=collect(RECIPE,grid,lambda v:v["sources"]==sources)
        rows={k:jobs[k,]["row"] for k in grid["part"]}
        flags=[k for k,v in rows.items() if "lost" in v]
        panels={k+"_"+side:score(rows,k+"_"+side,flags) for k in CASES for side in ("p","m")}
        tests=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromNames(
            [__package__+".test_"+k for k in ("receiver","stream","vector")]))
        if not tests.wasSuccessful():
            flags.append("tests")
        quality={k:{i:j for i,j in v.items() if i!="samples"} for k,v in rows.items()}
        evidence("summary",dict(sources=sources,inputs=inputs,tests=tests.testsRun,flags=flags,
            failures=[str(v[0]) for v in tests.failures+tests.errors],quality=quality,panels=panels))
        verdict("gap" if flags else "diagnostic")
