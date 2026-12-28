"""Check the first universal tie by a pair mixture and a separate direct search."""
from fractions import Fraction as F
import json
from pathlib import Path

from . import loan
from .batch import plain, submit, tests
from .interleave import apply, channels, mix, replay, utility

WORST = (F(15,12614),F(12599,12614))
PARTS = [f"b{i}" for i in range(8)]+[f"d{i}" for i in range(30)]


def mixture(code,pair):
    eye = tuple(tuple(int(i==w) for w in code) for i in range(6))
    first = mix(eye,loan.SWAP,2)
    second = mix(eye,pair,2)
    both = mix(first,pair,2)
    return tuple(tuple(392*x+70*y+70*z+20*w for x,y,z,w in zip(*row))
                 for row in zip(eye,first,second,both))


def bound(z):
    rows = loan.incoming(z)
    total = sum(sum(v[:2]) for v in rows.values())
    top = 0
    for code in loan.ENCODERS:
        for pair in loan.PAIRS:
            mat = mixture(code,pair)
            top = max(top,sum(utility(apply(mat,rows,a)) for a in loan.BITS))
    return F(top,752*16*loan.D*total)


def direct(z,j):
    rows = loan.incoming(z)
    total = sum(sum(v[:2]) for v in rows.values())
    best = -1
    pair = loan.PAIRS[j]
    prefixes = channels(4,16)
    for _,code,path,mat in prefixes.values():
        end = mix(mat,pair,16)
        banks = [apply(end,rows,a) for a in loan.BITS]
        n = sum(map(utility,banks))
        if n>best:
            best,encoder,program,arrival = n,code,path+(pair,),banks
    gate = [max((loan.read(bank,m,F(0),"none") for m in loan.PAIRS),key=lambda q:q[0])
            for bank in arrival]
    w = dict(code=encoder,path=program,maps=[g[1] for g in gate],rules=[g[2] for g in gate])
    value = F(best,16*loan.D*total*16**5)
    check = replay(w,z,16,5)
    flags = []
    if check!=replay(w,z,16,6) or check["score"]!=value:
        flags.append("physical flips")
    return dict(flags=flags,z=z,j=j,best=value,policy=w,execution=check,distinct=len(prefixes),
                multiplicity=sum(row[0] for row in prefixes.values()))


def scan(i):
    data = json.loads((Path(__file__).parent/"limit.json").read_text())["results"][f"c{32+i}"]
    flags,proof,spans = [],{},[]
    for key,v in data["corners"].items():
        z = F(key)
        reserve = F(v[0])
        b = bound(z)
        proof[z] = [reserve,b,F(v[1])]
        if b!=reserve:
            flags.append(["mixture",z])
    # Difference between two convex linear envelopes on their common subdivision.
    for l,r,x,y,*_ in data["segments"]:
        for u,v,w,q,*_ in data["four"]["segments"]:
            lo,hi = max(F(l),F(u)),min(F(r),F(v))
            if lo>=hi:
                continue
            a,b = F(w)-F(x),F(q)-F(y)
            gains = (a+b*lo,a+b*hi)
            if min(gains)<0:
                flags.append(["negative",lo,hi])
            if max(gains)>0:
                spans.append([lo,hi,*gains])
    return dict(flags=flags,proof=proof,spans=spans)


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.retention.test_fifth")
    i = int(k[1:])
    return plain(scan(i) if k[0]=="b" else direct(WORST[i//15],i%15))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    corners = {z:c for k in PARTS[:8] for z,c in rows[k]["proof"].items()}
    spans = [s for k in PARTS[:8] for s in rows[k]["spans"]]
    missing = {F(z) for z,v in corners.items() if F(v[2])>F(5,24)}
    if missing!=set(WORST):
        flags.append("other corners need a direct check")
    direct_checks = []
    for z in WORST:
        group = [rows[k] for k in PARTS[8:] if rows[k]["z"]==str(z)]
        maximum = max(F(r["best"]) for r in group)
        n = sum(r["multiplicity"] for r in group)
        if (sorted(r["j"] for r in group)!=list(range(15)) or
                maximum!=F(corners[str(z)][0]) or n!=9*15**4):
            flags.append(["search",str(z)])
        direct_checks.append([str(z),n,str(maximum)])
    return dict(flags=flags,tests=rows["tests"]["tests"],fourth=spans,
                pairs=len(corners),checked=direct_checks)


if __name__=="__main__":
    submit("latchbound",PARTS,["five-plan.md","limit.json","flight.py","interleave.py",
           "test_fifth.py"],evaluate,review)
