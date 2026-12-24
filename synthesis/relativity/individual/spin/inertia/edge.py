"""Resolve the last one-error eclipse edge without changing the optical calibration."""
from fractions import Fraction as F
from functools import lru_cache
import json
from itertools import product
import sys

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import hermes as h
from .limit import I, U, s, r, c

SOURCE = dict(previous=h.SOURCE, files={k:sha(h.HERE/k) for k in
              ("edge.py","frequencies.json","hermes-examples.json","hermes-limits.json")})
GRID = dict(tile=list(range(64)))
DEPTH = 8
BUDGET = 32000
TARGET = {"profile":I(F("9.0669")).a, "free":I(F("9.0899")).a}
X,Y,A,H,INC,SPEED = h.box("spectra",2)
PROJ = r.cos_bound((90-INC)*r.PI/180)


def point(x):
    return I.raw(x,x)


def velocity(x,y):
    # Increasing in y, decreasing in x. Keep the whole inclination interval.
    root = s.cbrt(x+y)
    return c.SPEED*y*PROJ/(root*root)


def clip():
    # A point above the cut even at the largest x excludes all larger y.
    lo,hi = Y.a,Y.b
    for _ in range(52):
        mid = (lo+hi)//2
        if velocity(point(X.b),point(mid)).a > SPEED.b:
            hi=mid
        else:
            lo=mid
    if hi < Y.b and velocity(point(X.b),point(hi)).a <= SPEED.b:
        raise ArithmeticError("velocity cut")
    return I.raw(Y.a,hi)


@lru_cache(maxsize=16384)
def masses(xl,xr,yl,yr):
    if (velocity(point(xr),point(yl)).a > SPEED.b or
        velocity(point(xl),point(yr)).b < SPEED.a):
        return None
    x,y = I.raw(xl,xr),I.raw(yl,yr)
    alpha,_,_,fac = s.mass_terms(x,y)
    # x*y/(x+y)^(1/3) increases separately in both masses.
    g = c.orbit(point(xr),point(yr))[0].b
    return g,alpha,(5*fac/y).b,(5*fac/x).b


def bounds(tile):
    if SOURCE["files"]["frequencies.json"]!="d1020af4d828781eee848526b3c5ab5b1d3ce8c8c47f4f40297a3d83c4c38fcd":
        raise ValueError("checked table")
    tables=json.loads((h.HERE/"frequencies.json").read_bytes())["tables"]

    @lru_cache(maxsize=16384)
    def spectrum(star,xl,xr,al,ar):
        return h.radii(star,I.raw(xl,xr),[I.raw(al,ar)],tables[star])

    ycut = clip()
    ia,ib = divmod(tile,8)
    a0,h0 = h.cell(A,ia,8),h.cell(H,ib,8)
    stack = [(0,h.cell(X,i,8),h.cell(ycut,j,8),a0,h0)
             for i,j in product(range(8),repeat=2)]
    best=dict.fromkeys(TARGET,0)
    count=[0]*(DEPTH+1)
    rejected=visits=unresolved=0
    while stack:
        depth,x,y,a,b=stack.pop()
        visits+=1
        data=masses(x.a,x.b,y.a,y.b)
        if data is None:
            rejected+=16**(DEPTH-depth)
            continue
        g,alpha,fa,fb=data
        first=h.scales(spectrum(0,x.a,x.b,a.a,a.b),fa,0)
        second=h.scales(spectrum(1,y.a,y.b,b.a,b.b),fb,1)
        vals=h.rates(g,alpha,first,second)
        if any(vals[k]>t for k,t in TARGET.items()):
            if depth<DEPTH and visits<BUDGET:
                halves=[[h.cell(v,j,2) for j in (0,1)] for v in (x,y,a,b)]
                stack.extend((depth+1,*cells) for cells in product(*halves))
                continue
            unresolved+=1
        count[depth]+=1
        best={k:max(best[k],vals[k]) for k in best}
    units=sum(n*16**(DEPTH-d) for d,n in enumerate(count))+rejected
    if units!=64*16**DEPTH:
        raise ArithmeticError("tile coverage")
    return dict(kept=count,excluded_units=rejected,total_units=units,visits=visits,
                unresolved=unresolved,upper96=best,ycut=ycut.b)


def score():
    data,ids=collect("j0651-hermes-edge",GRID,lambda v:v["sources"]==SOURCE)
    rows=[data[i,]["row"] for i in GRID["tile"]]
    if sum(v["total_units"] for v in rows)!=(8*2**DEPTH)**4 or any(
            v["ycut"]!=clip().b for v in rows):
        raise ArithmeticError("incomplete cover")
    best={k:max(v["upper96"][k] for v in rows) for k in TARGET}
    demo=json.loads((h.HERE/"hermes-examples.json").read_bytes())
    slow=demo["results"]["spectra/2"]["witnesses"]["eclipses/profile"]["profile"]
    # Independent outward-rounded direct sum at a nearly extremal point.
    state=slow["state"]
    recalculated=h.audit(state,h.a.exact(state),h.box("spectra",2),"profile",slow["spin"])
    if recalculated["interval96"]!=slow["interval96"] or min(best.values())<slow["interval96"][1]:
        raise ArithmeticError("direct sum")
    margins={k:{name:[float(h.band(name,n)[0]-F(v,U)) for n in (0,1,2)]
                for name in h.PRINTS} for k,v in best.items()}
    return dict(sources=SOURCE,inputs=ids,unit=U,depth=DEPTH,targets=TARGET,
                upper96=best,upper={k:v/U for k,v in best.items()},below_edge=margins,
                example=recalculated,tiles=rows,ycut=clip().b/U,
                unresolved=sum(v["unresolved"] for v in rows),
                visits=sum(v["visits"] for v in rows))


if __name__=="__main__":
    action,*args=sys.argv[1:]
    if action=="score":
        evidence("summary",score())
    elif action=="tile":
        tile=int(args[0])
        evidence("reading",dict(parameters=dict(tile=tile),sources=SOURCE,row=bounds(tile)))
    else:
        raise ValueError(action)
    verdict("diagnostic")
