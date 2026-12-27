"""Score receivers with neither a common phase nor access to the hidden assignment."""
from collections import Counter
from itertools import permutations
from math import factorial
from pathlib import Path
from . import orbitshift as o
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-orbitshift"
FILES = [*(D/y for y in ("__init__.py","protocol.md","beyond-plan.md","beyond-plan-push.json",
                          "orbitshift.py","test_orbitshift.py")),
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
SPLIT = {5:1,7:1,11:1,13:2,17:6,19:18}
PARTS = ["tests",*(f"wire-{m}-{i}" for m in range(2,9) for i in range(m)),
         *(f"path-{m}-{i}" for m,c in SPLIT.items() for i in range(c))]


def wire(m,i):
    flags = []
    tail = [a for a in range(m) if a!=i]
    count = Counter()
    best = None
    least = None
    for rest in permutations(tail):
        p = (i,)+rest
        b = o.blind(p)
        count[b] += 1
        cost = sum(map(len,o.compile_line(p)))
        if best is None or (b,cost,p)<best:
            best = (b,cost,p)
        if b==2*m+2:
            least = cost if least is None else min(cost,least)
        if b<min(1<<m,2*m+2) and m>=3:
            flags.append(list(p))
    shift = tuple((k+1)%m for k in range(m))
    if o.blind(shift)!=1<<m:
        flags.append("invisible")
    return dict(flags=flags,counts=dict(count),best=best,least=least)


def path(m,i):
    flags = []
    p = o.one_orbit(m)
    gates = o.compile_line(p)
    reverse = tuple(reversed(range(m)))
    hist = Counter()
    reflected = Counter()
    trials = 0
    for x in range(i,1<<m,SPLIT[m]):
        y = o.route(x,gates)
        # Compare with endpoint permutation and check commutation with a single
        # translation. Its powers cover every possible offset, on either side.
        if (y!=o.permute(x,p) or o.route(y,gates[::-1])!=x or
            o.route(o.rotate(x,m,1),gates)!=o.rotate(y,m,p[1])):
            flags.append(["gates",x])
        distance = o.gap(x,y,m)
        hist[distance] += 1
        reflected[min(distance,o.gap(x,o.permute(y,reverse),m))] += 1
        both = x.bit_count() in (0,1,m-1,m)
        if both!=(distance==0):
            flags.append(["collision",x])
        # Every offset for the four small rings. For larger rings check the
        # reduced distance on all words plus the literal decoder on a subset.
        if m<=13 or x%257==0:
            for k in range(m):
                slid = o.rotate(x,m,k)
                for side,raw in enumerate((slid,o.route(slid,gates))):
                    trials += 1
                    if o.classify(x,raw,p)!=(None if both else side):
                        flags.append(["decoder",x,k,side])
        # Verify the radius at its two nearest balls on every word.
        if distance%2:
            flags.append(["weight",x])
    return dict(flags=flags,hist=dict(hist),reflected=dict(reflected),trials=trials,
                wiring=list(p),gates=sum(map(len,gates)),depth=len(gates))


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_orbitshift")
    kind,m,i = part.split("-")
    return (wire if kind=="wire" else path)(int(m),int(i))


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    minima,rings = {},{}
    for m in range(2,9):
        group = [rows[f"wire-{m}-{i}"] for i in range(m)]
        b,c,p = min(tuple(r["best"]) for r in group)
        n = sum(sum(r["counts"].values()) for r in group)
        if n!=factorial(m) or (m in (5,7) and b!=2*m+2):
            flags.append(m)
        minima[str(m)] = dict(blind=b,swaps=c,permutation=p,tested=n)
    for m,n in SPLIT.items():
        group = [rows[f"path-{m}-{i}"] for i in range(n)]
        item = {k:group[0][k] for k in ("wiring","gates","depth")}
        item["trials"] = sum(r["trials"] for r in group)
        for key in ("hist","reflected"):
            h = Counter()
            for r in group:
                h.update({int(z):v for z,v in r[key].items()})
            if sum(h.values())!=1<<m or (key=="hist" and h[0]!=2*m+2):
                flags.append([m,key])
            item[key] = {str(k):v for k,v in sorted(h.items())}
        rings[str(m)] = item
    return dict(flags=flags,tests=rows["tests"]["tests"],best=minima,rings=rings)


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
