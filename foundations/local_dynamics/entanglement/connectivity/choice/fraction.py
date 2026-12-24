"""Can incomplete use of the shared selection transfer across chain lengths?"""
from collections import defaultdict
import math
import numpy as np
from ...batch import main
from ..shape import profile
from ..source import graph
from .kernel import correlation

Q=np.arange(401)/400
DRAWS=2048


def basis(n,d,m):
    local=n-1
    coordinated=n*np.array([correlation(math.pi/(2*j),d,m,0,96) for j in n])
    return local[None,:]+Q[:,None]*(coordinated-local)[None,:]


def run(dimension,count,split,rho,block):
    d,m,k=int(dimension),int(count),int(block)
    source=graph()
    scores=np.zeros((1+DRAWS,len(Q)))
    reference=np.zeros(1+DRAWS)
    records={}
    seeds=[]
    for j,key in enumerate(sorted(source)):
        data=source[key]
        n=np.array(sorted(data))
        obs,err=np.array([data[i] for i in n]).T
        use=n<=5 if split=="short" else np.ones(n.shape,dtype=bool)
        sigma=err[use]
        z=n[use]-obs[use]
        cov=sigma[:,None]*sigma[None,:]*float(rho)**abs(n[use,None]-n[None,use])
        inv=np.linalg.inv(cov)
        h=basis(n,d,m)
        ref=n*np.cos(math.pi/(2*n))
        _,gain=profile(z[None,:],ref[None,use],inv)
        # Match the random deviates across alternatives. Refit each draw.
        seed=[20261220,337,j,k,int(100*float(rho)),int(split=="short")]
        seeds.append(seed)
        y=np.random.default_rng(seed).multivariate_normal(ref[use]*gain[0,0],cov,size=DRAWS)
        inputs=np.vstack((z,y))
        r,rv=profile(inputs,ref[None,use],inv)
        s,sv=profile(inputs,h[:,use],inv)
        scores+=s
        reference+=r[:,0]
        records[key]=n,obs,err,use,ref,h,rv[0,0],sv[0]
    best=scores.argmin(axis=1)
    idx=best[0]
    improvement=reference-scores.min(axis=1)
    near=Q[scores[0]<=scores[0,idx]+3.841459]
    series={}
    for key,(n,obs,err,use,ref,h,r,v) in records.items():
        def check(w,f):
            delta=n-w*f-obs
            return dict(visibility=float(w),signed=delta.tolist(),z=(delta/err).tolist(),
                        hold_rms=float(np.mean(delta[~use]**2)**.5) if (~use).any() else None)
        series[key]=dict(training=n[use].tolist(),testing=n[~use].tolist(),n=n.tolist(),
                         reference=check(r,ref),mixture=check(v[idx],h[idx]),
                         local=check(v[0],h[0]),always=check(v[-1],h[-1]))
    return dict(measured=dict(q=float(Q[idx]),range_at_cut=[float(near[0]),float(near[-1])],
                        ref_cost=float(reference[0]),best_cost=float(scores[0,idx]),
                        local_cost=float(scores[0,0]),always_cost=float(scores[0,-1]),
                        improvement=float(improvement[0]),series=series),
                seeds=seeds,draws=DRAWS,exceed=int(np.sum(improvement[1:]>=improvement[0])),
                histogram=np.bincount(best[1:],minlength=len(Q)).tolist())


def reduce(data):
    groups=defaultdict(list)
    for (d,m,split,rho,k),r in sorted(data.items()):
        groups["/".join((d,m,split,rho))].append(r)
    results={}
    for label,blocks in groups.items():
        n=sum(r["draws"] for r in blocks)
        if len(set(tuple(map(tuple,r["seeds"])) for r in blocks))!=len(blocks):
            raise ValueError("Repeated simulation block")
        hist=np.sum([r["histogram"] for r in blocks],axis=0)
        first=blocks[0]["measured"]
        if hist.sum()!=n or any(abs(r["measured"]["best_cost"]-first["best_cost"])>1e-5
                                for r in blocks):
            raise ArithmeticError("Inconsistent calibration")
        p=(sum(r["exceed"] for r in blocks)+1)/(n+1)
        results[label]=dict(**first,draws=n,tail=p,se=math.sqrt(p*(1-p)/n),
                            null_range=[float(Q[i]) for i in np.searchsorted(np.cumsum(hist),n*np.array([.025,.975]))])
    return dict(results=results)


if __name__=="__main__":
    main(run,reduce)
