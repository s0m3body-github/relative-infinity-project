"""An out-and-back energy pattern and a finite signal delay on the same graph."""
import math
import random
import sys
from itertools import product
from statistics import median
import numpy as np
from scipy.sparse import diags,csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.sparse.linalg import cg
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from . import mesh

SIZES=(4096,65536)


def loops(a,seed,avoid,steps=32,draws=8192):
    # The return retraces the walk exactly. Count undirected contacts once
    # for the entire stored configuration, irrespective of how often revisited.
    rng=np.random.default_rng([seed,452])
    n=a.shape[0]
    x=start=rng.integers(n,size=draws)
    previous=np.full(draws,-1)
    records=[]
    for _ in range(steps):
        lo=a.indptr[x]
        width=a.indptr[x+1]-lo
        u=rng.random(draws)
        other=(width>1)&(previous>=0)&avoid
        rank=(u*(width-other.astype(int))).astype(int)
        y=a.indices[lo+rank]
        # Replace the forbidden choice with the unused last port.
        y=np.where(other&(y==previous),a.indices[lo+width-1],y)
        records.append(np.minimum(x,y).astype(np.int64)*n+np.maximum(x,y))
        previous,x=x,y
    ordered=np.sort(np.stack(records),axis=0)
    count=1+(np.diff(ordered,axis=0)!=0).sum(axis=0)
    hist=np.bincount(count)
    return dict(mean=float(count.mean()),se=float(count.std(ddof=1)/math.sqrt(draws)),
                histogram={str(i):int(v) for i,v in enumerate(hist) if v},back_at_half=float(np.mean(start==x)))


def source(a,i):
    # Unit central load with ground at most eight hops away. Normalize the
    # Green function to specify the load without an embedding or length unit.
    dist=mesh.distances(a,[i])[0]
    cut=min(8,int(max(dist)))
    active=np.flatnonzero(dist<cut)
    L=diags(a.sum(axis=1).A1,format="csr")-a
    rhs=(active==i).astype(float)
    v,flag=cg(L[active,:][:,active],rhs,rtol=2.e-11,atol=1.e-14,maxiter=3000)
    if flag or min(v)<-1.e-8:
        raise ArithmeticError(("grounded field",flag,float(min(v))))
    phi=np.zeros_like(dist)
    phi[active]=np.maximum(v,0.)
    q=1/phi[i]
    phi*=q
    current=L@phi
    err=max(float(np.max(abs(current[active]-rhs*q))),abs(float(current.sum())))
    if err>1.e-8:
        raise ArithmeticError("field balance")
    # Interior endpoints on opposite sides in graph distance.
    layer=np.flatnonzero(dist==max(1,cut//2))
    home=int(layer[0])
    other=mesh.distances(a,[home])[0]
    end=int(layer[other[layer].argmax()])
    if end==home:
        end=i
    return dict(profile=phi,error=err,charge=float(q),cut=cut,ends=[home,end])


def endpoints(a):
    return np.repeat(np.arange(a.shape[0]),np.diff(a.indptr)),a.indices


def transport(a,links,u,n,hist,rule):
    left,right=links
    x=u/(2*n)
    log_f=-2*n*np.arctanh(x)
    w=(x[left]*x[right] if rule=="pair" else ((x[left]+x[right])/2)**2)
    if len(hist)==1:
        log_joint=int(next(iter(hist)))*np.log1p(-w)
    else:
        coeff=np.zeros(1+max(map(int,hist)))
        for k,r in hist.items():
            coeff[int(k)]=r/sum(hist.values())
        joint=np.polynomial.polynomial.polyval(1-w,coeff)
        log_joint=np.log(np.minimum(1.,joint))
    private=log_f-np.bincount(left,weights=log_joint,minlength=len(u))
    # Reconstruct the rate directly from independent private and incident
    # bits. The common edge occurs once, not twice, in a joint success.
    degree_product=np.multiply.reduceat(np.exp(log_joint),a.indptr[:-1])
    service=np.exp(private)*degree_product
    direct=service[left]*service[right]/np.exp(log_joint)
    cost=np.exp(log_joint-log_f[left]-log_f[right])
    bad=private>2.e-12
    return dict(cost=cost,impossible=int(bad.sum()),bad_on_ground=int(np.sum(bad&(u==0))),
        max_log_private=float(max(private)),mismatch=float(max(abs(direct*cost-1))))


def screen(a,links,u,n,hist,rule,ends):
    ans=transport(a,links,u,n,hist,rule)
    cost=ans.pop("cost")
    if ans["mismatch"]>1.e-10:
        raise ArithmeticError("edge consistency")
    if ans["impossible"]:
        return ans
    weighted=csr_matrix((cost,a.indices,a.indptr),shape=a.shape)
    home,away=ends
    travel=dijkstra(weighted,indices=ends)
    outward=float(travel[0,away])
    back=float(travel[1,home])
    if not math.isclose(outward,back,abs_tol=1.e-10):
        raise ArithmeticError("reciprocal propagation")
    clocks=np.exp(-2*n*np.arctanh(u[ends]/(2*n)))
    empty=float(mesh.distances(a,[home])[0,away])
    # Deterministic sum of expected waits along a route chosen in advance.
    return dict(ans,empty_hops=empty,loaded_hops=outward,extra_wait=outward-empty,
                observer_round_trip=float(clocks[0]*(outward+back)),
                remote_round_trip=float(clocks[1]*(outward+back)),
                clock_ratio=float(clocks[0]/clocks[1]))


def sample(shape,size,block):
    size=int(size)
    seed=135771+int(block)
    if shape.startswith("grid"):
        d=int(shape[-1])
        a=mesh.torus(round(size**(1/d)),d)
    else:
        kind=next(r for r in mesh.RULES if shape.startswith(r))
        a,_=mesh.split(size,int(shape[len(kind):]),kind,seed)
    i=random.Random(seed+112).sample(range(a.shape[0]),8)[0]
    field=source(a,i)
    phi=field.pop("profile")
    loops_by_mode={name:loops(a,seed,avoid) for name,avoid in (("walk",False),("drift",True))}
    alternatives={"one":(1,{"1":1}),"repeat":(64,{"1":1}),"fresh":(64,{"64":1})}
    alternatives.update({k:(64,v["histogram"]) for k,v in loops_by_mode.items()})
    rows={}
    edges=endpoints(a)
    for name,(n,hist) in alternatives.items():
        for level,u in (("weak",.005*phi),("deep",.5*phi),("raised",.5*phi+.005)):
            for rule in ("pair","mean"):
                tag="/".join([name,level,rule])
                rows[tag]=screen(a,edges,u,n,hist,rule,field["ends"])
    return dict(shape=shape,size=str(size),block=block,seed=seed,root=i,n=a.shape[0],
                field=field,loops=loops_by_mode,transport=rows)


def review():
    packets,hashes=parents("cells-path")
    data={}
    for params,files in packets:
        r=files["paths.json"]
        if any(r[k]!=v for k,v in params.items()) or len(r["transport"])!=30:
            raise ValueError("unmatched path record")
        data[r["shape"],int(r["size"]),r["block"]]=r
    if set(data)!=set(product(mesh.SHAPES,SIZES,mesh.BLOCKS)):
        raise ValueError("incomplete path series")
    groups={}
    for shape,size in product(mesh.SHAPES,SIZES):
        rows=[data[shape,size,b] for b in mesh.BLOCKS]
        loops_by_mode={mode:[r["loops"][mode]["mean"] for r in rows] for mode in ("walk","drift")}
        gates={}
        for case in rows[0]["transport"]:
            trials=[r["transport"][case] for r in rows]
            valid=[r for r in trials if not r["impossible"]]
            def collect(key):
                return median([v[key] for v in valid]) if valid else None
            gates[case]=dict(available=len(valid),median_delay=collect("extra_wait"),
                median_clock_ratio=collect("clock_ratio"),median_round_trip=collect("observer_round_trip"),
                bad_ground=sum(v["bad_on_ground"] for v in trials),
                bad_interior=sum(v["impossible"]-v["bad_on_ground"] for v in trials))
        groups[shape+"/"+str(size)]=dict(contacts=loops_by_mode,cases=gates,
                    seeds=[r["seed"] for r in rows],roots=[r["root"] for r in rows])
    evidence("paths",dict(inputs=hashes,groups=groups))
    verdict("diagnostic")


if __name__=="__main__":
    if sys.argv[1]=="review":
        review()
    else:
        evidence("paths",sample(*sys.argv[1:]))
        verdict("diagnostic")
