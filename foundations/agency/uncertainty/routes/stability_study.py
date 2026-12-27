"""Fresh renewal and permanent faults agree on single-use channels."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from math import comb
from . import stability as s
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-stability"
FILES = [*(D/x for x in ("__init__.py","stability-plan.md","stability.py","test_stability.py",
                         "coherent.json","nmr.json")),
         f"rip_queue/studies/{NAME}.json",f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
V = (60,64,66,68,70,75,90)
E = (0,1,2,4,5,7)
PARTS = ["tests",*(f"law-{v}-{e}" for v in V for e in E),*(f"paired-{v}" for v in V)]


def paired(v):
    flags = []
    p = F(v,100)
    w = 2*p-1
    # Compare every output record, not just empirical means.
    for n in range(1,11):
        permanent = [F(0)]*(n+1)
        fresh = [F(0)]*(n+1)
        for word in product((0,1),repeat=n):
            h = sum(word)
            permanent[h] += (1-w)*F(1,1<<n)+w*(h==n)
            fresh[h] += p**h*(1-p)**(n-h)
        for dist in (permanent,fresh):
            if sum(dist)!=1 or sum(i*val for i,val in enumerate(dist))!=n*p:
                flags.append(n)
        if n==2:
            delta = permanent[2]-fresh[2]
            if delta!=w*(1-w)/4:
                flags.append("covariance")
        if (n==1)!=(permanent==fresh):
            flags.append("sensitivity")
        if not s.adaptive(n,50,v):
            flags.append("dominance")
    plan = s.design(v,0)
    n,k = plan["strict_n"],plan["strict_over"]
    probs = [F(comb(n,j),1<<n) for j in range(k+1)]
    miss = (1-w)*sum(probs)
    if miss<F(plan["mixture_floor"]):
        flags.append("floor")
    return dict(flags=flags,w=str(w),covariance=str(delta),permanent_miss=float(miss),
                renewed_miss_upper=.01)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_stability")
    kind,*items = part.split("-")
    return (s.design if kind=="law" else paired)(*map(int,items))


def review(rows):
    flags = [k for k,v in rows.items() if v["flags"]]
    report = {}
    for v in V:
        report[str(v)] = []
        last = 0
        for e in E:
            trial = rows[f"law-{v}-{e}"]
            if trial["possible"]!=(v>50+2*e):
                flags.append(["gap",v,e])
            if not trial["possible"]:
                report[str(v)].append(None)
                continue
            if trial["n"]<last:
                flags.append(["order",v,e])
            last = trial["n"]
            report[str(v)].append([last,trial["strict_n"]])
    return dict(flags=flags,tests=rows["tests"]["tests"],errors=list(E),budgets=report)


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
