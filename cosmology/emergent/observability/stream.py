"""Verification with characteristic shifts, exact local subflows and no Fourier solver."""
import json
import sys
import math
import unittest
from pathlib import Path
from functools import lru_cache
import numpy as np
from numba import njit
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

AREA=Path(__file__).parent
RECIPE="observability-stream-run"


def prepare(j,sign,n,box):
    p=j/8 if j<9 else .5
    angle=math.acos(1-2*p)*(-1 if j==9 else 1)
    c=np.array([1+np.exp(-1j*angle),1-np.exp(-1j*angle)])*.5
    x=np.arange(-box*n,box*n)/n
    a=.85
    r=x*math.sin(a)
    w=np.sqrt(2*math.sin(a)**2/(np.cosh(2*r)+math.cos(a)))
    theta=np.arctan(np.tanh(r)*math.tan(.5*a))
    u=w*np.exp(1j*theta)
    z=np.stack([u*c[0],u.conj()*c[0],u*c[1],u.conj()*c[1]],axis=1)
    return z,1+sign*.04*np.tanh(x/2)


@njit(inline="always")
def kick(a,b,c,d,dt,lam):
    r=a.real*a.real+a.imag*a.imag
    l=b.real*b.real+b.imag*b.imag
    x=c.real*c.real+c.imag*c.imag
    y=d.real*d.real+d.imag*d.imag
    return (a*np.exp(1j*dt*(l+y)),b*np.exp(1j*dt*(r+x)),
            c*np.exp(1j*dt*(l+y+lam*(x-y))),d*np.exp(1j*dt*(r+x-lam*(x-y))))


@njit
def evolve(z,m,n,count,order,lam):
    direction=1 if count>0 else -1
    half=direction*.5/n
    co,si=np.cos(m*half),-1j*np.sin(m*half)
    buf=np.empty_like(z)
    N=len(m)
    for it in range(abs(count)):
        for side in range(2):
            for i in range(N):
                if side==0:
                    a,b,c,d=z[i,0],z[i,1],z[i,2],z[i,3]
                else:
                    a,b,c,d=buf[i,0],buf[i,1],buf[i,2],buf[i,3]
                if side==order:
                    a,b,c,d=kick(a,b,c,d,half,lam)
                co0,si0=co[i],si[i]
                a,b,c,d=co0*a+si0*b,co0*b+si0*a,co0*c+si0*d,co0*d+si0*c
                if side!=order:
                    a,b,c,d=kick(a,b,c,d,half,lam)
                if side==0:
                    right,left=i+direction,i-direction
                    if right==N:
                        right=0
                    if left==N:
                        left=0
                    buf[right,0],buf[left,1],buf[right,2],buf[left,3]=a,b,c,d
                else:
                    z[i,0],z[i,1],z[i,2],z[i,3]=a,b,c,d


def observe(z,x,n,lam):
    power=z.real*z.real+z.imag*z.imag
    rho=power.sum(axis=1)
    q=rho.sum()
    i=len(x)//2
    a,b,c,d=z[i]
    r,l,w,v=power[i]
    diff=sum(f*(z[i+j]-z[i-j]) for j,f in ((1,.75),(2,-.15),(3,1/60)))*n
    S=a+b+c+d
    slope=diff[1]+diff[3]-diff[0]-diff[2]
    dz=slope+1j*((l+v)*(a+c)+(r+w)*(b+d)+lam*(w-v)*(c-d)-S)
    return np.sum(x*rho)/q,-(dz/S).imag/math.cos(.85),q/n,abs(S)


def run(key):
    side,j,grid=key.split("_")
    j,n=int(j),int(grid[1:])
    lam=0. if j==10 else 1/3
    box=48 if grid[0]=="w" else 32
    z,m=prepare(j,1 if side=="p" else -1,n,box)
    x=np.arange(-box*n,box*n)/n
    samples=[observe(z,x,n,lam)]
    for _ in range(128):
        evolve(z,m,n,n//128,int(grid[0]=="b"),lam)
        samples.append(observe(z,x,n,lam))
    X,y,Q,amp=np.array(samples).T
    if not np.isfinite(samples).all():
        raise ArithmeticError("nonfinite reading")
    return dict(X=X.tolist(),y=y.tolist(),drift=float(max(abs(Q-3.4))),
                tap=float(min(amp)/amp[0]),initial=float(y[0]))


def limit(low,high):
    return (4*high-low)/3


def labels(arr,eps,groups=None):
    """Cover a finite set with arbitrary midpoint decoders, allowing known side information."""
    links=np.max(abs(arr[:,None,:]-arr[None,:,:]),axis=2)>2*eps
    adjacent=[sum(1<<int(i) for i in np.flatnonzero(row)) for row in links]
    @lru_cache(None)
    def answer(mask):
        if not mask:
            return 0
        first=mask & -mask
        rest=mask^first
        pool=rest & ~adjacent[first.bit_length()-1]
        best=mask.bit_count()
        take=pool
        while True:
            if all(not (take & bits) for j,bits in enumerate(adjacent) if take>>j&1):
                best=min(best,1+answer(rest^take))
            if best==1 or not take:
                return best
            take=(take-1)&pool
    if groups is None:
        return answer((1<<len(arr))-1)
    return max(answer(sum(1<<j for j in g)) for g in groups)


def feasible(points,radius):
    # Every nonempty intersection of these boxes contains its lower-left corner.
    low=points-radius
    high=points+radius
    groups=set()
    for x in low[:,0]:
        for y in low[:,1]:
            keep=(low[:,0]<=x)&(low[:,1]<=y)&(high[:,0]>=x)&(high[:,1]>=y)
            if np.any(keep):
                groups.add(tuple(map(int,np.flatnonzero(keep))))
    return sorted(groups)


def score(rows,side,prior,flags):
    out={}
    for obs,eps in (("X",1.e-6),("y",1.e-4)):
        def data(grid):
            z=np.stack([rows[f"{side}_{j}_{grid}"][obs] for j in range(11)])
            return z-z[0]
        a=[data("a"+str(n)) for n in (128,256,512,1024,2048)]
        b=[data("b"+str(n)) for n in (256,512,1024)]
        ref=limit(a[-2],a[-1])
        old=np.array([prior["records"][str(j)][obs] for j in range(11)])
        diff=ref[:,::2]-(old-old[0])
        coarse=abs(ref-limit(a[-3],a[-2]))
        other=abs(ref-limit(b[-2],b[-1]))
        box=abs(data("w512")-a[2])
        err=4*np.maximum.reduce([coarse,other,box])+2.e-12
        u=float(np.max(err[:9]))
        info={}
        for factor in (.1,1.,10.,100.):
            e=eps*factor
            counts=[]
            for i in range(129):
                z=ref[:9,:i+1]
                counts.append([labels(z,e+u),labels(z,e),labels(z,e-u) if e>u else 9])
            bits=[(r[1]-1).bit_length() for r in counts]
            info[str(factor)]=dict(counts=counts,bits=bits,changes=[
                [k,row[1],bits[k]] for k,row in enumerate(counts) if k==0 or row!=counts[k-1]],
                ambiguous=[k for k,(lo,_,hi) in enumerate(counts) if lo!=hi])
        points=np.array([prior["records"][str(j)]["difference_port"] for j in range(9)])
        leak={}
        for rad in (0.,.05,.125,.25,.5,.75,1.):
            groups=feasible(points,rad)
            leak[str(rad)]=dict(max_states=max(map(len,groups)),
                labels=labels(ref[:9],eps,groups),lo=labels(ref[:9],eps+u,groups),
                hi=labels(ref[:9],eps-u,groups) if eps>u else 9)
        dx=abs(ref[8])
        hit=np.flatnonzero(dx>2*eps)
        first=int(hit[0]) if len(hit) else None
        changes=[float(np.max(abs(h-l))) for h,l in zip(a[1:],a[:-1])]
        if np.max(abs(diff))>u+prior["levels"][obs]["largest_U"] or not all(
                y<x for x,y in zip(changes,changes[1:])):
            flags.append(side+" "+obs+" refinement")
        out[obs]=dict(max_old_change=float(np.max(abs(diff))),changes=changes,
            richardson=float(np.max(coarse)),ordering=float(np.max(other)),
            box=float(np.max(box)),allowance=u,first=first,info=info,leak=leak,
            quiet=float(max(abs(ref[10]))),conjugate=float(max(abs(ref[9]-ref[4]))),
            signed=ref[:9].tolist())
    return out


if __name__=="__main__":
    recipe=AREA.parents[2]/"rip_queue"/"recipes"/(RECIPE+".json")
    grid=dict(part=json.loads(recipe.read_bytes())["parameters"]["part"]["choices"])
    sources={**{k:sha(AREA/k) for k in ("stream.md","stream.py","test_stream.py","vector_results.json",
        "hidden-state.md","forecast.md")},"recipe":sha(recipe)}
    if len(sys.argv)>1:
        key=sys.argv[1]
        try:
            row=run(key)
        except (ValueError,ArithmeticError) as err:
            row=dict(lost=str(err))
        evidence("reading",dict(parameters=dict(part=key),sources=sources,row=row))
        verdict("gap" if "lost" in row else "diagnostic")
    else:
        jobs,inputs=collect(RECIPE,grid,lambda v:v["sources"]==sources)
        rows={k:jobs[k,]["row"] for k in grid["part"]}
        flags=[k for k,r in rows.items() if "lost" in r or r["drift"]>1e-8 or r["tap"]<.1]
        original=json.loads((AREA/"vector_results.json").read_bytes())["panels"]
        panels={} if flags else {s:score(rows,s,original[k],flags)
                                 for s,k in (("p","primary"),("m","reverse"))}
        tests=unittest.TextTestRunner(verbosity=2).run(
            unittest.defaultTestLoader.loadTestsFromName(__package__+".test_stream"))
        if not tests.wasSuccessful():
            flags.append("tests")
        evidence("summary",dict(sources=sources,inputs=inputs,tests=tests.testsRun,flags=flags,
            failures=[str(v[0]) for v in tests.failures+tests.errors],panels=panels))
        verdict("gap" if flags else "diagnostic")
