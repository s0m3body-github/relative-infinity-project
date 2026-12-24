"""Profile the angular law and test the improvement under a calibrated quadratic null."""
from collections import defaultdict
import math
import numpy as np
from ..batch import main
from .source import graph

POWERS = np.linspace(1.,4.,601)
NULL = 200
DRAWS = 2048


def lever(n,powers):
    # All 2N oriented links have the same continuous-angle contrast.
    return n[None,:]*np.tanh(-.5*powers[:,None]*np.log(np.tan(np.pi/(4*n))))


def profile(y,h,inv):
    # y = N - I. Rows are observations, each column of the output is a power.
    # Unconstrained values above one cannot improve the physical prediction.
    norm = np.sum((h@inv)*h,axis=1)
    cross = (y@inv)@h.T
    v = np.clip(cross/norm[None,:],0.,1.)
    constant = np.sum((y@inv)*y,axis=1)
    cost = constant[:,None]-v*(2*cross-v*norm[None,:])
    return cost,v


def run(group,split,rho,block):
    source = graph()
    groups = list(source) if group=="all" else [group]
    total = np.zeros((1+DRAWS,len(POWERS)))
    saved = {}
    seeds = []
    rng_rho = float(rho)
    for name in groups:
        n = np.array(sorted(source[name]))
        observed,err = np.asarray([source[name][k] for k in n]).T
        use = (n<=5) if split=="short" else np.ones(n.shape,dtype=bool)
        sigma = err[use]
        z = n[use]-observed[use]
        h = lever(n[use],POWERS)
        cov = sigma[:,None]*sigma[None,:]*rng_rho**abs(n[use,None]-n[None,use])
        inv = np.linalg.inv(cov)
        cost,gain = profile(z[None,:],h,inv)
        center = h[NULL]*gain[0,NULL]
        # Draw once per apparatus per replicate. Refit visibility on every draw.
        seed = [20261220,list(source).index(name),int(block),int(rng_rho*100),
                int(split=="short"),int(group=="all")]
        seeds.append(seed)
        ys = np.random.default_rng(seed).multivariate_normal(center,cov,size=DRAWS)
        simulated,_ = profile(ys,h,inv)
        total[0] += cost[0]
        total[1:] += simulated
        saved[name] = (n,observed,err,use,gain[0])
    best = total.argmin(axis=1)
    chi0 = total[:,NULL]
    change = chi0-total.min(axis=1)
    i = best[0]
    estimates = {}
    for name,(n,observed,err,use,g) in saved.items():
        def score(j):
            delta = n-g[j]*lever(n,POWERS)[j]-observed
            return dict(v=float(g[j]),signed=delta.tolist(),z=(delta/err).tolist(),
                        hold_rms=float(np.mean(delta[~use]**2)**.5) if (~use).any() else None)
        estimates[name] = dict(n=n.tolist(),trained=n[use].tolist(),quadratic=score(NULL),fit=score(i))
    near = POWERS[total[0]<=total[0,i]+3.841459]
    return dict(observed=dict(quadratic=float(chi0[0]),improvement=float(change[0]),p=float(POWERS[i]),
                              interval=[float(near[0]),float(near[-1])],estimates=estimates),
                draws=DRAWS,seed=seeds,
                exceed_gain=int((change[1:]>=change[0]).sum()),
                exceed_null=int((chi0[1:]>=chi0[0]).sum()),
                histogram=np.bincount(best[1:],minlength=len(POWERS)).tolist())


def reduce(data):
    groups = defaultdict(list)
    for (group,split,rho,_),item in sorted(data.items()):
        groups["/".join((group,split,rho))].append(item)
    out = {}
    for key,items in groups.items():
        first = items[0]["observed"]
        n = sum(r["draws"] for r in items)
        if any(abs(r["observed"]["p"]-first["p"])>1e-8 or
               abs(r["observed"]["improvement"]-first["improvement"])>1e-5 for r in items):
            raise ValueError("Host-dependent fit")
        if len({tuple(map(tuple,r["seed"])) for r in items})!=len(items):
            raise ValueError("Duplicate replicate block")
        def tail(k):
            p = (1+sum(r[k] for r in items))/(1+n)
            return [p,math.sqrt(p*(1-p)/n)]
        hist = np.sum([r["histogram"] for r in items],axis=0)
        if hist.sum()!=n:
            raise ValueError("Draw count")
        out[key]=dict(**first,draws=n,improvement_tail=tail("exceed_gain"),
                      lack_of_fit_tail=tail("exceed_null"),
                      null_range=[float(POWERS[j]) for j in np.searchsorted(np.cumsum(hist),
                                                                          n*np.array([.025,.975]))])
    return dict(series=out)


if __name__=="__main__":
    main(run,reduce)
