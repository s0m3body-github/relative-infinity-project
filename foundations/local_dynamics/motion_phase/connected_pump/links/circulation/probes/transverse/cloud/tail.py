"""Check the occupation cutoff with a longer spectrum on the same initial Hamiltonian."""
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
from rip_queue.science import evidence, verdict
from rip_queue.parallel_reductions import parents
from . import study as s


def omitted(E,dim,cut,N,T):
    # At any fixed chemical potential the levels above the long solve contribute
    # at most their number times the occupation of the last resolved level.
    def weight(x):
        return expit((x-E)/T)
    def solve(at_upper):
        def total(x):
            p=weight(x)
            return p.sum()+(dim-len(E))*p[-1]*at_upper-N
        return brentq(total,E[0]-200,E[-1]+200)
    lo,hi=solve(1.),solve(0.)
    retained_lo,retained_hi=[weight(m)[:cut].sum() for m in (lo,hi)]
    old,bound=s.occupation(E[:s.COUNT],N,T,cut,dim)
    # Retained unnormalized occupations in the short calculation are all
    # at least as large as their exact counterparts. After normalization
    # the TV distance is bounded by the largest omitted fraction.
    if np.min(old-weight(hi)[:cut]) < -1.e-10:
        raise ArithmeticError("chemical potential ordering")
    return dict(lower=max(0.,1-retained_hi/N),upper=max(0.,1-retained_lo/N),original=bound)


def run(case,twist):
    d,l=case.split("-")
    q=s.config(d,l)
    g=s.build(q,float(twist)*np.pi,l)
    E,U,meta=s.c.prepare(g,s.KEEP+3,144)
    cut=s.divide(E,s.WIDTH)[-1][-1]
    result={}
    for name,(T,pops) in s.PREPS.items():
        by=[omitted(E,len(g.z)*g.h,cut,n,T) for n in pops]
        result[name]={k:float(np.average([v[k] for v in by],weights=pops)) for k in by[0]}
        z=result[name]
        if z["upper"]>z["original"]+1.e-9 or z["lower"]>z["upper"]+1.e-10:
            raise ArithmeticError("occupation bracket")
    return dict(case=case,twist=twist,cut=cut,meta=meta,rows=result)


if __name__=="__main__":
    if sys.argv[1]=="run":
        evidence("bound",run(*sys.argv[2:]))
    else:
        entries,hashes=parents("tube2-tail")
        out={}
        for p,files in entries:
            r=files["bound.json"]
            if any(r[k]!=v for k,v in p.items()):
                raise ValueError("wrong spectrum")
            out.setdefault(r["case"],{})[r["twist"]]=r
        if len(out)!=12 or any(set(g)!={"-0.5","0.5"} for g in out.values()):
            raise ValueError("missing spectrum")
        evidence("summary",dict(rows=out,inputs=hashes))
    verdict("diagnostic")
