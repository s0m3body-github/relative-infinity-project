"""Direct prediction tails and single-epoch influence on the apparent decay."""
import sys
import numpy as np
from rip_queue.science import evidence,verdict
from . import j1537 as j, verify

N=65536
SCHEMES=("paired","nearby","gaussian")
PROBS=[.02275013195,.158655254,.5,.841344746,.97724986805]


def refit(omit,scheme,n=N):
    d,y,s=verify.design("")
    use=np.arange(13)!=omit-1
    a=(d/s[:,:,None])[:,use]
    h=np.einsum("aji,ajk->jik",a,a)
    rhs=np.einsum("aji,aj->ji",a,(y/s)[:,use])
    cov=np.linalg.inv(h.sum(axis=0))
    p=cov@rhs.sum(axis=0)
    if not omit:
        np.testing.assert_allclose(p[2:],j.calibration.direct()[0][2:],atol=1.e-7)
    rng=np.random.default_rng(53571+omit)
    if scheme=="gaussian":
        draws=rng.multivariate_normal(p[2:],cov[2:,2:],size=n)
    else:
        # Keep each of the three 2020/21 pairs separated by about 3 days together.
        ids=(np.arange(13) if scheme=="paired" else np.array([0,1,2,3,4,5,6,7,7,8,8,9,9]))[use]
        group,index=np.unique(ids,return_inverse=True)
        k=len(group)
        samples=[]
        for i in range(0,n,4096):
            w=rng.multinomial(k,np.full(k,1/k),size=min(4096,n-i))[:,index]
            mat=(w@h.reshape(len(index),-1)).reshape(-1,5,5)
            v=w@rhs
            ok=np.linalg.matrix_rank(mat)==5
            samples.append(np.linalg.solve(mat[ok],v[ok,:,None])[:,2:,0])
        draws=np.vstack(samples)
    inside=(draws[:,2]>=1/2.25)&(draws[:,2]<=1/.25)
    return p[2:],draws[inside],dict(singular=int(n-len(draws)),outside=int(sum(~inside)),
                                   nonpositive=int(sum(draws[:,2]<=0)),used=int(sum(inside)))


def packet(omit,scheme,n=N,extra_fields=None):
    central,draws,counts=refit(omit,scheme,n)
    assert counts["singular"]+counts["outside"]+counts["used"]==n
    impacts=j.external(draws)
    if extra_fields is not None:
        for key,projection in extra_fields.items():
            if key in impacts:raise ValueError("duplicate field")
            impacts[key]=impacts["shk"]+np.interp(1/draws[:,2],j.catalog()["kpc"],projection)
    I,_=j.epochs.stellar_table("stress","smooth",120)
    rng=np.random.default_rng(15371155)
    data=j.CENTRE[:,None]+j.ERR[:,None]*rng.normal(size=(6,len(draws)))
    obs=-136.6+.3*rng.normal(size=len(draws))
    out={}
    for name in ("alternate","reference"):
        for anchor in j.ANCHORS:
            q=j.orbit(data,I,name,anchor,"nominal")
            for f in (*j.FIELDS,*(extra_fields or {})):
                diff=j.decay(q,impacts[f])-obs
                quantiles=np.quantile(diff,PROBS)
                # Bound the fraction of all trials at or above the observed value
                # even if every singular or off-grid draw went one way.
                hits=int(sum(diff>=0))
                out[f"{name}/{anchor}/{f}"]=dict(q=quantiles.tolist(),
                    includes=bool(quantiles[0]<=0<=quantiles[-1]),
                    fractions=[hits/n,(hits+n-len(diff))/n])
    return dict(omit=omit,scheme=scheme,n=n,counts=counts,central=central.tolist(),rows=out)


def reduce(packets):
    todo={(i,s) for i in range(14) for s in SCHEMES}
    grid={}
    for p,files in packets:
        a=files["tails.json"]
        key=p["omit"],p["scheme"]
        if (a["omit"],a["scheme"])!=key or key not in todo or a["n"]!=N or len(a["rows"])!=24:
            raise ValueError("unexpected forecast")
        todo.remove(key)
        grid[key]=a
    if todo:raise ValueError("missing omissions")
    result={}
    for scheme in SCHEMES:
        full=grid[0,scheme]
        detail={}
        for tag in full["rows"]:
            values=[grid[i,scheme]["rows"][tag] for i in range(1,14)]
            high=[a["q"][-1] for a in values]
            detail[tag]=dict(flip=[i+1 for i,a in enumerate(values) if a["includes"]!=full["rows"][tag]["includes"]],
                             upper_span=[min(high),max(high)])
        result[scheme]=dict(full=full,influence=detail,epochs=[grid[i,scheme] for i in range(1,14)])
    return dict(probabilities=PROBS,schemes=result)


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("j1537-tails")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        evidence("tails",packet(int(sys.argv[1]),sys.argv[2]))
    verdict("diagnostic")
