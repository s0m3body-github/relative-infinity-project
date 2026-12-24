"""An integer cover of the parameter domain for reciprocal quadratic filters."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product,permutations
import json
from math import lcm
from pathlib import Path
import sys
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import survey as a

HERE = Path(__file__).resolve().parent
RECIPE = HERE.parents[5]/"rip_queue/recipes/world-isotropy-cover-run.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("exclusion.md","certificate.py","test_certificate.py","survey_results.json")
SOURCES = {**a.SOURCES,**{k:sha(HERE/k) for k in FILES},"proof":sha(RECIPE)}
KEYS = [tuple(map(int,v)) for v in a.KEYS]
ORIGIN = (0,0,0)
ONE = {ORIGIN:1}


def mul(*args):
    v = ONE
    for q in args:
        out = defaultdict(int)
        for (i,j,k),x in v.items():
            for (p,r,s),y in q.items():
                out[i+p,j+r,k+s] += x*y
        v = out
    return v


def add(*args):
    out = defaultdict(int)
    for c,u in args:
        for i,v in u.items():
            out[i] += c*v
    return {i:v for i,v in out.items() if v}


AXES = [{ORIGIN:2,**{tuple(k*int(t==i) for t in range(3)):-1 for k in (-1,1)}}
        for i in range(3)]
P = add(*[(1,x) for x in AXES])
Q = add(*[(1,mul(x,x)) for x in AXES])


def compose(v):
    u,b,d,y = map(F,v)
    c,e,f = -b/12-5*y/22,-b/24-5*y/11,3*u/640+y/2
    constant = add((u,ONE),(-b,P),(d,mul(P,P)),(c,Q))
    terms = []
    for x in AXES:
        s = add((1,constant),(u/24,x),(e,mul(P,x)),(f,mul(x,x)))
        terms.append((-1,mul(x,s,s)))
    return add(*terms)


def baseline(v):
    z = compose(v)
    out = {k:z.get(k,F(0)) for k in KEYS}
    out["angle"] = sum(x*F(i**4-3*i*i*j*j,6*(i*i+j*j+k*k))
                       for (i,j,k),x in z.items() if (i,j,k)!=ORIGIN)
    return out


def forms():
    unit = [tuple(int(i==j) for j in range(4)) for i in range(4)]
    d = [baseline(e) for e in unit]
    mixed = {(i,j):baseline(tuple(x+y for x,y in zip(unit[i],unit[j])))
             for i in range(4) for j in range(i)}
    out = {}
    for key in ["angle",*KEYS]:
        M = [[F(0)]*4 for _ in range(4)]
        for i in range(4):
            M[i][i] = d[i][key]
            for j in range(i):
                M[i][j] = M[j][i] = (mixed[i,j][key]-d[i][key]-d[j][key])/2
        scale = lcm(*(x.denominator for row in M for x in row))
        out[key] = (scale,tuple(tuple(int(v*scale) for v in row) for row in M))
    return out


RAW = forms()
FORMS = [(k,m) for k,(_,m) in RAW.items()]


def values(v):
    return {k:sum(F(v[i])*v[j]*m[i][j] for i,j in product(range(4),repeat=2))/scale
            for k,(scale,m) in RAW.items()}


def vertices(m,r):
    for i,j,k in product((-1,1),repeat=3):
        yield m[0],m[1]+i*r[1],m[2]+j*r[2],m[3]+k*r[3]


def residual(M,r):
    return sum(abs(M[i][j])*r[i]*r[j] for i,j in product(range(1,4),repeat=2))


def interval(M,m,r,tail=None):
    n,b,d,y = m
    e,f,g,h = [u*n+v*b+w*d+z*y for u,v,w,z in M]
    v = n*e+b*f+d*g+y*h
    w = 2*(abs(f)*r[1]+abs(g)*r[2]+abs(h)*r[3])
    w += residual(M,r) if tail is None else tail
    return v-w,v+w


def cover(i,j):
    r = (0,96,5,50)
    start = (320,104,5*(2*i-7),50*(2*j-7))
    base = [(k,M,residual(M,r)) for k,M in FORMS]
    counts = Counter()
    stack = [(start,0)]
    visited,depth = 0,0
    limit = 16
    volume = 0
    while stack and visited<240000:
        m,t = stack.pop()
        visited += 1
        depth = max(depth,t)
        for k,M,tail in base:
            lo,hi = interval(M,m,r,tail)
            if hi<0 or (k=="angle" and lo>0):
                counts[str(k)] += 1
                volume += 8**(limit-t)
                break
        else:
            if t==limit:
                stack.append((m,t))
                break
            stack.extend((v,t+1) for v in vertices(tuple(2*a for a in m),r))
    remaining = sum(8**(limit-t) for m,t in stack)
    assert remaining+volume==8**limit
    return dict(visited=visited,depth=depth,cuts=dict(counts),remaining=remaining,
                example=stack[-1] if stack else None,denominator=8**limit)


def run(key):
    if key=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromNames(
            [__package__+".test_survey",__package__+".test_certificate"])
        result = unittest.TextTestRunner(verbosity=2).run(suite)
        return dict(ok=result.wasSuccessful(),tests=result.testsRun)
    return cover(*map(int,key.split("-")))


def score():
    data,ids = collect("world-isotropy-cover-run",GRID,lambda z:z["sources"]==SOURCES)
    old = json.loads((HERE/"survey_results.json").read_bytes())
    changed = sorted(k for k,v in a.SOURCES.items() if old["sources"].get(k)!=v)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] and changed==["test_survey.py"] else ["verification"]
    rows = {k:data[k,]["row"] for k in GRID["part"][1:]}
    if set(rows)!={f"{i}-{j}" for i,j in product(range(8),repeat=2)}:
        flags.append("missing boxes")
    cuts = Counter()
    for z in rows.values():
        cuts.update(z["cuts"])
    unresolved = [k for k,z in rows.items() if z["remaining"]]
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,changed=changed,
                visited=sum(z["visited"] for z in rows.values()),cuts=dict(cuts),
                depth=max(z["depth"] for z in rows.values()),unresolved=unresolved,
                coefficients={str(k):v for k,v in RAW.items()},rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = not z.get("ok",True) or bool(z.get("remaining"))
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"] or z["unresolved"])
    verdict("gap" if fail else "diagnostic")
