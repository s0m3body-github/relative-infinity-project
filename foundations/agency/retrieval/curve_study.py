"""Certify the purchase decision for the continuum by exact affine bounds."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

from ..retention.limit_study import pieces
from .batch import plain, submit, tests
from .line import Route, optimize
from .world import check, execute

ROUTES = dict(now=Route(0,0,turn=F(1)),one=Route(1,1,turn=F(1)),
              loss=Route(1,1,turn=F(1),s=F(255,256)),two=Route(2,2,turn=F(1)),
              weaker=Route(0,0,turn=F(225,256)),
              noisier=Route(1,1,turn=F(1),retention=F(1)),
              quiet=Route(1,1),copy=Route(1,1,"copy"),
              folded=Route(1,1,turn=F(63,64)**3,retention=F(1)))
GRID = list(product(ROUTES,range(8)))
PARTS = [f"c{i}" for i in range(len(GRID))]


def route(name):
    return ROUTES[name]


def certify(name,i):
    path = route(name)
    flags = []
    data = dict(name=name,slab=i,flags=flags)

    @lru_cache(None)
    def support(z,mode):
        policy = optimize(z,path,mode)
        if check(policy,z,path):
            flags.append(["execution",z,mode])
        a,c = [execute(policy,F(u),path)["score"] for u in (0,1)]
        if a+(c-a)*z!=policy["score"]:
            flags.append(["line",z,mode])
        return a,c-a,policy

    for mode in ("optional","skip"):
        lines = pieces(F(i,8),F(i+1,8),lambda z:support(z,mode)[:2])
        data[mode] = [(lo,hi,a,b) for lo,hi,(a,b) in lines]
    knots = sorted({x for m in ("optional","skip") for v in data[m] for x in v[:2]})
    points = []
    for z in knots:
        a,b = [support(z,m)[2] for m in ("optional","skip")]
        gain = a["score"]-b["score"]
        if gain<0 or (gain==0 and a["paid"]):
            flags.append(["tie",z])
        points.append((z,b["score"],gain,a["paid"]))
    data["corners"] = points
    return data


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.retrieval.test_curve")
    return plain(certify(*GRID[int(k[1:])]))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    result = {}
    for name in ROUTES:
        slabs = [rows[k] for k in PARTS if rows[k]["name"]==name]
        for mode in ("optional","skip"):
            last = F(0)
            earlier = None
            for slab in slabs:
                pts = {F(z):F(b)+(F(g) if mode=="optional" else 0)
                       for z,b,g,_ in slab["corners"]}
                for row in slab[mode]:
                    l,r,a,b = map(F,row)
                    if (last!=l or r<=l or pts[l]!=a+b*l or pts[r]!=a+b*r or
                            (earlier and (earlier[0]!=pts[l] or earlier[1]>b))):
                        flags.append(["incomplete",name,mode,row])
                    last,earlier = r,(pts[r],b)
            if last!=1:
                flags.append(["end",name])
        gains = {F(z):F(g) for slab in slabs for z,_,g,_ in slab["corners"]}
        xs = sorted(gains)
        positive = []
        for l,r in zip(xs,xs[1:]):
            if not (gains[l] or gains[r]):
                continue
            if positive and positive[-1][1]==l and gains[l]:
                positive[-1][1] = r
            else:
                positive.append([l,r])
        result[name] = dict(corners=len(xs),min=min(gains.values()),max=max(gains.values()),
                           spans=positive,at_zero=gains[0],at_one=gains[1],
                           minimum_at=[x for x in xs if gains[x]==min(gains.values())])
    path = Path(__file__).parent
    controls = json.loads((path/"tracepath.json").read_text())
    return plain(dict(flags=flags,tests=rows["tests"]["tests"],bounds=result,
                      route_counts={key:len(v) for key,v in controls["audit"]["strict"].items()}))


if __name__=="__main__":
    submit("tracebound",PARTS,["fold-plan.md","test_curve.py","tracepath.json",
           "../retention/limit_study.py","../retention/wear_study.py","../retention/loan_study.py",
           "../retention/interleave.py"],evaluate,review)
