"""Statistical experiment and independent replays of the original physical tag."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json
from . import search as s
from .. import mark_study as old
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-search"
FILES = [*(D/x for x in ("__init__.py","protocol.md","plan-push.json","search.py","test_search.py")),
         old.__file__,*old.FILES,old.D/"mark.json",f"rip_queue/studies/{NAME}.json",
         f"rip_queue/recipes/{NAME}-run.json",f"rip_queue/recipes/{NAME}-score.json"]
PORTS = (1,2,3,4,8,16,32,64)
PARTS = ["tests","controls",*(f"law-{m}-{e}" for m in PORTS for e in (0,1,2,4,8)),
         *(f"full-{m}-{e}" for m in range(1,5) for e in range(3)),
         *(f"replay-{j}" for j in range(20))]


def deadline(m,e):
    cap = m*(4*e+24)
    curve = s.law(m,e,cap)
    t = next(i for i,v in enumerate(curve) if 100*v<=1)
    fixed = next(i for i in range(m*(2*e+2),cap+1) if 100*s.fixed(m,e,i)<=1)
    flags = []
    if any(v<0 or v>u for u,v in zip(curve,curve[1:])) or fixed<t:
        flags.append("probability")
    for n in (t-1,t,fixed-1,fixed):
        if not e and curve[n]!=F(sum(comb(n-m,j) for j in range(m)),1<<(n-m)):
            flags.append(n)
        if curve[n]>s.fixed(m,e,n):
            flags.append(["allocation",n])
    return dict(m=m,e=e,first=t,balanced=fixed,flags=flags,
                adaptive_pair=[str(x) for x in curve[t-1:t+1]],
                fixed_pair=[str(s.fixed(m,e,n)) for n in (fixed-1,fixed)],
                fixed_at_first=float(s.fixed(m,e,t)))


def direct(m,e):
    flags = []
    curve = s.law(m,e,32)
    for n in range(33):
        if s.optimal(m,e,n)!=curve[n]:
            flags.append(["search",n])
    n = 15
    alive = [0]*(n+1)
    for word in range(1<<n):
        r = s.Scan(m,e)
        alive[0] += 1
        for j in range(n):
            r.ingest(word>>j&1)
            alive[j+1] += not r.excluded
    if [F(v,1<<n) for v in alive]!=curve[:n+1]:
        flags.append("trajectories")
    return dict(flags=flags,words=1<<n,optimal=len(curve))


def controls():
    flags = []
    for m in PORTS:
        for e in (0,1,2):
            for seed in (0,1):
                for shared in (False,True):
                    r = s.Scan(m,e)
                    for j in range(1000):
                        r.ingest(seed if shared else seed^(j&1))
                    if r.excluded==shared:
                        flags.append([m,e,seed,shared])
    return dict(flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_search",old.__package__+".test_mark",
                     old.__package__+".test_traffic")
    if part=="controls":
        return controls()
    key,*args = part.split("-")
    if key=="replay":
        saved = json.loads((old.D/"mark.json").read_text())["results"]
        keys = old.PARTS[1+int(args[0])::20]
        return dict(replayed=len(keys),flags=[k for k in keys if old.evaluate(k)!=saved[k]])
    return (deadline if key=="law" else direct)(*map(int,args))


def review(rows):
    flags = [k for k,v in rows.items() if v["flags"]]
    repeated = sum(v.get("replayed",0) for v in rows.values())
    if repeated!=len(old.PARTS)-1:
        flags.append("legacy")
    return dict(flags=flags,replay=repeated,tests=rows["tests"]["tests"],
                trajectories=sum(v.get("words",0) for v in rows.values()),
                trees=sum(v.get("optimal",0) for v in rows.values()),
                first={str(e):[[m,rows[f"law-{m}-{e}"]["first"],rows[f"law-{m}-{e}"]["balanced"]]
                               for m in PORTS] for e in (0,1,2,4,8)})


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
