"""Challenge a single cycle using all small cycle types and raw histories."""
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
from . import cycle as c
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-permutation"
FILES = [*(D/y for y in ("__init__.py","protocol.md","cross.json",
                          "cycle-plan.md","late-plan-push.json","cycle.py","test_cycle.py")),
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
V = (60,64,66,68,70,75,90)
PARTS = ["tests",*(f"maps-{v}-{n}" for v in V for n in (1,2,4,8)),
         *(f"price-{v}-{i}" for v in V for i in range(4)),*(f"raw-{v}" for v in V)]


def types(m,cap):
    if not m:
        yield ()
    for k in range(min(m,cap),0,-1):
        for rest in types(m-k,k):
            yield (k,)+rest


def maps(w,n):
    flags = []
    count = 0
    d,a,b = c.model(w,n)
    stream = c.traces(d,a,b)
    cache = {():{0:1}}
    best = []
    for m in range(1,21):
        scale = d**m
        t = cache[m,] = next(stream)
        best.append(c.twice(t)/(2*scale))
        for parts in types(m,m):
            count += 1
            if len(parts)>1:
                table = cache[parts] = c.combine(cache[parts[:1]],cache[parts[1:]])
                if c.twice(table)<=c.twice(t):
                    flags.append(["merge",parts])
            if not (c.floor(parts,w)<F(c.twice(cache[parts]),2*scale)):
                if parts[0]>1:
                    flags.append(["floor",parts])
    return dict(flags=flags,types=count,cycle=best)


def raw(w):
    # Enumerate *every* bit, without replacing histories by pass/no-pass flags.
    a,b = w.numerator,w.denominator-w.numerator
    flags = []
    count = 0
    for m,n in ((2,1),(3,1),(4,1),(2,2),(3,2),(2,3),(4,2),(2,4)):
        index = range(m)
        ones = (1<<n)-1
        den = (a+b)*(1<<(2*n))
        for parts in ([(m,),(2,2)] if m==4 else [(m,)]):
            mapping = [i^1 if len(parts)==2 else (i+1)%m for i in index]
            overlap = 0
            for z in product(range(1<<n),repeat=2*m):
                count += 1
                first = prod(b+a*(1<<(2*n))*(z[i]==z[m+i]==ones) for i in index)
                second = prod(b+a*(1<<(2*n))*(z[i]==z[m+mapping[i]]==ones) for i in index)
                overlap += min(first,second)
            if F(overlap,2*den**m)!=c.risk(parts,w,n):
                flags.append([m,n,parts])
    return dict(flags=flags,records=count)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_cycle")
    kind,v,*items = part.split("-")
    w = F(int(v)-50,50)
    if kind=="raw":
        return raw(w)
    i = int(items[0])
    if kind=="maps":
        return maps(w,i)
    checks = [c.thresholds(w,n,256) for n in range(i+1,33,4)]
    return dict(flags=[p["flags"] for p in checks if p["flags"]],checks=checks)


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    result = {}
    for v in V:
        w = F(v-50,50)
        cells = [x for i in range(4) for x in rows[f"price-{v}-{i}"]["checks"]]
        record = {}
        for label in ("cycle","pairs"):
            items = [x[label] for x in cells if label in x]
            cost = min(p["cost"] for p in items)
            answers = [p for p in items if p["cost"]==cost]
            size = 1 if label=="cycle" else 2
            def limit(m):
                return c.floor((m,) if label=="cycle" else (2,)*(m//2),w)
            m = size
            while limit(m)>=F(1,100):
                m += size
            if cost>=min(2*33*m,2*257):
                flags.append(["outside search",v,label])
            record[label] = dict(minimum_ports=m,solutions=answers)
        result[str(v)] = record
    return dict(flags=flags,tests=rows["tests"]["tests"],best=result,
                types=sum(x.get("types",0) for x in rows.values()),
                records=sum(x.get("records",0) for x in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
