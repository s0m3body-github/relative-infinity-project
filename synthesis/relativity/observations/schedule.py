"""Calibrate J1537 parallax error procedures with the actual 13-visit design."""
import sys
import unittest
import numpy as np
from rip_queue.science import evidence,verdict
from . import verify

KINDS=("quoted","nearby","stationary","same","opposite","half","random","annual","heavy")
GROUP=np.array([0,1,2,3,4,5,6,7,7,8,8,9,9])
SHARDS=16
N=256
B=4096
P=[.02275013195,.158655254,.841344746,.97724986805]


def inputs():
    d,y,s=verify.design("")
    d0,y0,r=verify.design(".preliminary")
    np.testing.assert_array_equal(d,d0)
    np.testing.assert_array_equal(y,y0)
    return d.reshape(-1,5),y.ravel(),np.diag(s.ravel()**2),np.diag(r.ravel()**2)


def noise(kind,x,v,raw):
    if kind in ("quoted","heavy"):return v
    if kind=="random":return raw
    if kind=="half":return raw+(v-raw)/4
    sig=np.sqrt(np.diag(v-raw))
    if kind=="nearby":
        link=np.equal.outer(np.r_[GROUP,GROUP+10],np.r_[GROUP,GROUP+10])
    elif kind=="stationary":
        link=np.kron(np.eye(2),np.ones((13,13)))
    elif kind in ("same","opposite"):
        link=np.kron([[1,1],[1,1]],np.eye(13))
        if kind=="opposite":sig[13:]*=-1
    elif kind=="annual":
        # Conservative stress. One shared systematic with the parallax sign.
        link=np.ones_like(v)
        sig*=np.where(x[:,4]<0,-1.,1.)
    else:raise ValueError(kind)
    return raw+np.outer(sig,sig)*link


def operator(x,v):
    a=np.linalg.solve(v,x).T
    return np.linalg.solve(a@x,a)


def operators(x,v,rng,grouped,b):
    ids=GROUP if grouped else np.arange(13)
    k=ids.max()+1
    count=rng.multinomial(k,np.full(k,1/k),size=b)[:,ids]
    w=np.tile(count,2)/np.diag(v)
    normal=(x.T*w[:,None,:])@x
    ok=np.linalg.matrix_rank(normal)==5
    a=np.linalg.inv(normal[ok])[:,4,:]
    return (a@x.T)*w[ok],count[ok],int(sum(~ok))


def score(bounds):
    a,b,c,d=bounds
    return np.array([sum((b<=0)&(c>=0)),sum((a<=0)&(d>=0)),sum(a>0),sum(d<0)]).astype(int).tolist()


def trial(kind,shard):
    x,y,v,raw=inputs()
    rng=np.random.default_rng(1537000+shard)
    true=noise(kind,x,v,raw)
    # Linear equivariance permits setting all five true parameters to zero.
    z=rng.standard_normal((26,N))
    if kind=="heavy":
        z=np.random.default_rng(1155000+shard).standard_t(5,(26,N))*np.sqrt(3/5)
    sim=np.linalg.cholesky(true)@z
    op=operator(x,v)
    u=operator(x,true)
    pred=op[-1]@sim
    known=u[-1]@sim
    sd=np.sqrt(op[-1]@v@op[-1])
    exact=np.sqrt(u[-1]@true@u[-1])
    real=u@y
    err=y-x@real
    def box(a,s):
        return score(a+np.array([-2,-1,1,2])[:,None]*s)
    tab=dict(direct=box(pred,sd),oracle=box(known,exact),hessian=box(pred,sd/np.sqrt(2)))
    lost={}
    for grouped,label in [(False,"paired"),(True,"nearby")]:
        # Each batch shares resample counts. Use independent batches for the MC error.
        ops,_,lost[label]=operators(x,v,rng,grouped,B)
        tab[label]=score(np.quantile(ops@sim,P,axis=0))
    return dict(kind=kind,shard=shard,n=N,b=B,scores=tab,singular=lost,
                gls=dict(fit=real[2:].tolist(),sigma=float(exact),
                         chi2=float(err@np.linalg.solve(true,err)),cov=(u@true@u.T)[2:,2:].tolist()))


def reduce(packets):
    todo={(k,s) for k in KINDS for s in range(SHARDS)}
    rows={}
    for p,f in packets:
        a=f["trial.json"]
        key=p["noise"],p["shard"]
        if key not in todo or key!=(a["kind"],a["shard"]) or a["n"]!=N or a["b"]!=B:
            raise ValueError("unexpected data set")
        todo.remove(key)
        rows[key]=a
    if todo:raise ValueError("missing schedules")
    summary={}
    for k in KINDS:
        a=rows[k,0]
        scores={}
        for name in a["scores"]:
            rates=np.array([rows[k,s]["scores"][name] for s in range(SHARDS)])/N
            np.testing.assert_allclose(rates[:,1:].sum(axis=1),1)
            scores[name]=dict(rate=rates.mean(axis=0).tolist(),
                              se=(rates.std(axis=0,ddof=1)/np.sqrt(SHARDS)).tolist())
        summary[k]=dict(gls=a["gls"],scores=scores)
    return dict(order=["within_one","within_two","too_high","too_low"],n=N*SHARDS,
                per_batch=N,resamples=B,summary=summary,raw=list(rows.values()))


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("j1537-schedule")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        from . import test_schedule
        suite=unittest.defaultTestLoader.loadTestsFromModule(test_schedule)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():raise ValueError("design")
        evidence("trial",trial(sys.argv[1],int(sys.argv[2])))
    verdict("diagnostic")
