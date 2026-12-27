"""Construct each record from latent modes separately from the scoring formula."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
from . import cross as x
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-cross"
OLD = D.parent/"routes"/"stability.json"
FILES = [*(D/y for y in ("__init__.py","protocol.md","plan-push.json","cross.py",
                          "test_cross.py")), OLD, f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
V = (60,64,66,68,70,75,90)
PARTS = ["tests","controls",*(f"case-{v}-{r}-{e}" for v in V for r in (4,3,2) for e in (0,1))]


def latent(v,r,e):
    # A quiet mode succeeds on a half of contacts, a bright mode on every one.
    w = 2*v-1
    def law(p):
        return (1-p,p)
    rows = defaultdict(F)
    common = defaultdict(F)
    for old,new,hold in product(range(2),repeat=3):
        mass = law(w)[old]*law(w)[new]*law(r)[hold]
        later = old if hold else new
        a,b = [law(1-e if i else F(1,2)) for i in (old,later)]
        for t in product(range(2),repeat=2):
            rows[t] += mass*a[t[0]]*b[t[1]]
        for t in product(range(2),repeat=4):
            common[t] += mass*a[t[0]]*a[t[1]]*b[t[2]]*b[t[3]]
    return rows,common


def marginal(w,mask):
    result = defaultdict(F)
    for t,p in w.items():
        result[tuple(v for i,v in enumerate(t) if mask>>i&1)] += p
    return result


def distance(p,q):
    return sum(abs(p[k]-q[k]) for k in p)/2


def check(v,r,e):
    flags = []
    j,shared = latent(v,r,e)
    if j!=x.pair(v,r,e) or sum(j.values())!=1:
        flags.append("latent")
    source,instrument = x.word(j,1),x.word(j,0)
    a,b = x.steps(j)
    if a-b!=2*r*(1-2*e)**2*(v-F(1,2))*(1-v):
        flags.append("contrast")
    if any(p!=shared[(i,k,m,l)] for (i,k,l,m),p in shared.items()):
        flags.append("common")
    delta = [distance(marginal(source,m),marginal(instrument,m)) for m in range(16)]
    if delta[15]!=a-b or any(delta[m] for m in (1,2,3,4,8,12)):
        flags.append("single round")
    # Compare raw likelihoods without division, including impossible words.
    masses = defaultdict(F)
    for t,p in source.items():
        s = x.score(t)
        masses[s] += p
        if p*({1:b,0:1,-1:a}[s])!=instrument[t]*({1:a,0:1,-1:b}[s]):
            flags.append("likelihood")
    if masses[1]!=a or masses[-1]!=b:
        flags.append("orientation")
    # A prewired receiver can play the crossed law even with no incoming payload.
    tape = {t[:2]+t[2:][::-1]:p for t,p in instrument.items()}
    if source!=tape:
        flags.append("scheduled replay")
    walk = {0:F(1)}
    for n,(num,den) in zip(range(33),x.errors(a,b)):
        risk = sum(p for k,p in walk.items() if k<0)+walk[0]/2
        if risk!=F(num,2*den):
            flags.append(n)
        nxt = defaultdict(F)
        for k,p in walk.items():
            for i,z in masses.items():
                nxt[k+i] += p*z
        walk = nxt
    return dict(flags=flags,plus=str(a),minus=str(b),tv=list(map(str,delta)),
                deadline=x.deadline(a,b),cov=str(j[1,1]-(e+(1-2*e)*v)**2))


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_cross")
    if part=="controls":
        rows = [check(v,r,e) for v,r,e in product((F(1,2),F(16,25),F(1)),(0,1),(F(0),F(1,2)))
                if v!=F(16,25) or not r or e]
        return dict(flags=[i for i,y in enumerate(rows) if y["flags"] or y["deadline"]],cases=len(rows))
    v,r,e = map(int,part.split("-")[1:])
    return check(F(v,100),F(r,4),F(e,16))


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    previous = json.loads(OLD.read_bytes())["results"]
    grid = {}
    for v in V:
        if F(previous[f"paired-{v}"]["covariance"])!=F(rows[f"case-{v}-4-0"]["cov"]):
            flags.append(["previous",v])
        for e in (0,1):
            cells = [rows[f"case-{v}-{r}-{e}"]["deadline"] for r in (4,3,2)]
            costs = [c["blocks"] for c in cells]
            if sorted(costs)!=costs or not all(c["at"]<=.01<c["before"] for c in cells):
                flags.append([v,e])
            grid[f"{v}-{e}"] = costs
    return dict(flags=flags,tests=rows["tests"]["tests"],replay=len(V),blocks=grid)


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
