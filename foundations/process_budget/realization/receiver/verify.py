"""Independent forward effects, fresh transfer scores and the observable labels."""
from functools import lru_cache
from math import comb
from itertools import combinations
from flint import acb, arb
import numpy as np
from . import score, fit, price
from .return_study import CHIPS
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = fit.HERE
PARTS = ["tests","labels","regress"]+CHIPS
FILES = [*(D/t for t in ("transfer.md","midpoints.json","motion.json","returns.json","scores.json",
                     "fits.json","targets.json","design.json","test_verify.py","test_pointer.py",
                     "test_score.py","test_targets.py","test_return.py","test_mid.py","price.py","score.py",
                     "targets.py","reserve.py","recovery.py","return_path.py","return_study.py","clock.py",
                     "manufacture.py","pointer.py","bench.py","fit.py")),
         *(D.parent/t for t in ("propagation.json","certificate.py","counting.py","five.py","transfer.py",
                  "recheck.py","measurements.json","transfer.json","five.json","field.py")),
         *sorted((D.parent/"input").glob("hp*")),
         score.targets.wave.__file__,"synthesis/consolidation/returns/pattern/compact/balls/field.json",
         "rip_queue/recipes/pointer-check-run.json","rip_queue/recipes/pointer-check-score.json",
         "rip_queue/studies/pointer-check.json"]


def readings(m,k,r):
    if not 208<=k<=240 or r not in (1,2):
        raise ValueError("Phase outside arc")
    if k%2==0:
        return score.tables(m,r)[k//2-104]
    raw = score.read("midpoints.json")["results"][f"{m}-{k}"]["snapshots"][-1]
    return raw["right"]+(raw["left"] if r==2 else [])


@lru_cache(None)
def effects(key):
    hi = score.read("fits.json")["results"][key]["hi"]
    m = hi["m"]
    a = [fit.unpack(v,m) for v in hi["raw"]]
    other = [[acb(int(i==j))-sum(d[i][j] for d in a) for j in range(m)] for i in range(m)]
    for v in a+[other]:
        price.minors(v)
    return a


def detector(key,k):
    row = score.read("fits.json")["results"][key]
    n,r = row["n"],row["sides"]
    if row["kind"]=="collective":
        m = row["hi"]["m"]
        z = acb(0,(k-224)*arb.pi()/256).exp()
        a,b = (2+z)/3,(z-1)*arb(2).sqrt()/3
        v = [arb(comb(n,j)).sqrt()*a**(n-j)*b**j for j in range(m)]
        p = [sum(v[i].conjugate()*h[i][j]*v[j] for i in range(m) for j in range(m)).real
             for h in effects(key)]
    else:
        z = acb(0,(k-2*row["angle"])*arb.pi()/256).exp()
        w = ((arb(2).sqrt()-acb(0,1)*z)/arb(6).sqrt())
        t = (w*w.conjugate()).real
        q = [comb(n,j)*t**j*(1-t)**(n-j) for j in range(n+1)]
        p = [sum(u*b for u,b in zip(q,col,strict=True))/fit.UNIT for col in zip(*row["hi"]["kernel"])]
    if not all(v>=0 for v in p) or not sum(p)<=1:
        raise ArithmeticError("Position law")
    out = [sum(q for x,q in zip(range(18,67,12),p,strict=True) if abs(x-y)<12)/r
           for y in (24,36,48,60)]*r
    diffs = [abs(a-arb(str(t))) for m in (60,90) for a,t in zip(out,readings(m,k,r),strict=True)]
    small = all(u<arb(".01") for u in diffs)
    if not small and not any(u>arb(".01") for u in diffs):
        raise ArithmeticError("Boundary")
    return list(map(float,out)),max(map(float,diffs)),small


def clique(y):
    count = y.shape[1]
    incompat = {i:set() for i in range(count)}
    for i,j in combinations(range(count),2):
        span = float(np.max(np.ptp(y[:,[i,j]],axis=(0,1))))
        if abs(span-.02)<1e-10:
            raise ArithmeticError("Ambiguous label edge")
        if span>.02:
            incompat[i].add(j)
            incompat[j].add(i)
    groups = []
    for i in range(count):
        for g in groups:
            if not incompat[i].intersection(g):
                g.append(i)
                break
        else:
            groups.append([i])
    best = []
    def visit(prefix,available):
        if len(prefix)>len(best):
            best[:] = prefix
        while available and len(prefix)+len(available)>len(best) and len(best)<len(groups):
            i = max(available,key=lambda u:len(incompat[u]&available))
            available.remove(i)
            visit(prefix+[i],available&incompat[i])
    visit([],set(range(count)))
    if len(best)!=len(groups):
        # Try a partition meeting the proved lower bound.
        buckets = [[j] for j in best]
        todo = sorted(set(range(count))-set(best),key=lambda j:-len(incompat[j]))
        def cover(j):
            if j==len(todo):
                return True
            for b in buckets:
                if not incompat[todo[j]].intersection(b):
                    b.append(todo[j])
                    if cover(j+1):
                        return True
                    b.pop()
            return False
        if not cover(0):
            raise ArithmeticError("Unresolved label bounds")
        groups = buckets
    width = max(float(np.max(np.ptp(y[:,g],axis=(0,1)))) for g in groups)
    if not width<.02:
        raise ArithmeticError("Label error")
    return dict(labels=len(groups),groups=groups,lower=best,width=width,
                minimum=min((float(np.max(np.ptp(y[:,[i,j]],axis=(0,1))))
                             for i,j in combinations(best,2)),default=None))


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_verify")
    if part=="regress":
        from .. import five,recheck
        original = recheck.verify()
        frozen = five.verify()
        s = tests(*[__package__+".test_"+k for k in ("targets","pointer","score","return","mid")])
        return dict(previous=original,five=frozen,**s)
    if part=="labels":
        return dict(**clique(np.array([[readings(m,k,1) for k in range(208,241)] for m in (60,90)])),
                    flags=[])
    row = score.read("fits.json")["results"][part]
    n,r = row["n"],row["sides"]
    base = fit.verify(row)
    data = score.read("returns.json")["results"]
    new = np.array(data["new-"+part]["read"])
    margins = data["old-"+part]["outside"]
    residual = {str(m):(new-np.array([readings(m,k,r) for k in range(209,240,2)])).tolist()
                for m in (60,90)}
    errors,miss,disagreement = [],[],[]
    for k in range(208,241):
        out,bound,ok = detector(part,k)
        physical = new[(k-209)//2] if k%2 else data["old-"+part]["read"][(k-208)//2]
        diff = float(max(abs(np.array(physical)-out)))
        if diff>1e-9 or abs(bound-.01)<=margins+1e-10:
            raise ArithmeticError("Unresolved physical decision")
        if not ok:
            miss.append(k)
        errors.append(bound)
        disagreement.append(diff)
    if any(k%2==0 for k in miss):
        raise ArithmeticError("Lost in-sample witness")
    return dict(n=n,verified=base,errors=errors,miss=miss,worst_new=max(errors[1::2]),
                worst=max(errors),difference=max(disagreement),signed=residual,flags=miss)


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Missing tests")
    return dict(tests=rows["tests"]["tests"]+rows["regress"]["tests"],labels=rows["labels"]["labels"],
                score={k:[rows[k]["n"],rows[k]["worst_new"],rows[k]["miss"]] for k in CHIPS},flags=[])


if __name__=="__main__":
    run("pointer-check",PARTS,FILES,evaluate,review)
