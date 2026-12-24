"""Optical restrictions implied by the spectroscopic two-error timing exception."""
from fractions import Fraction as F
from functools import lru_cache
import io
from itertools import product
import json
import sys
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import edge as e
from .edge import I,U,c,r,h,point

SOURCE=dict(previous=e.SOURCE,files={k:sha(h.HERE/k) for k in
            ("conditions.py","conditions.md","test_conditions.py","hermes-edge.json")})
TABLE=json.loads((h.HERE/"frequencies.json").read_bytes())["tables"]
LOW=dict(printed=h.band("eclipses",2)[0],rounded=h.band("eclipses",2)[0]-F(".0015"))
NARROW=h.band("eclipses",1)[0]-F(".001")
TARGET={"profile":I(F("9.0625")).a,"free":I(F("9.0765")).a}
LEVELS=(2,3,4)
KEYS=("M1","M2","R1","R2","K1","K2","weighted","primary","secondary")
LIMIT=55000


def example():
    return json.loads((h.HERE/"hermes-edge.json").read_bytes())["example"]


def tracking(p,f1,f2,edge):
    # All coefficients are upper bounds. Round the required fractions down.
    need=max(0,U-h.up(p*edge.denominator,edge.numerator))
    return (need*U//(f1+f2),max(0,need-f2)*U//f1,max(0,need-f1)*U//f2)


@lru_cache(maxsize=16384)
def envelope(star,xl,xr,al,ar):
    x,a=I.raw(xl,xr),I.raw(al,ar)
    f=h.frequency(x,a)
    low,high=h.DOMAINS[star]
    table=TABLE[star]
    i=(f.a-low)*h.N//(high-low)
    j=min(h.N,(f.b-low)*h.N//(high-low)+1)
    if not (0<=i<=j<=h.N and h.knot(star,i)<=f.a<=f.b<=h.knot(star,j)):
        raise ValueError("outside table")
    def chord(k,t):
        l,u=h.knot(star,k),h.knot(star,k+1)
        if not l<=t<=u:
            raise ArithmeticError("panel")
        return tuple(h.up((u-t)*m+(t-l)*n,u-l) for m,n in zip(table[k],table[k+1]))
    pairs=([chord(i,f.a),chord(j-1,f.b),*table[i+1:j]] if i<j else [table[i]])
    return max(v[0] for v in pairs),max(v[1] for v in pairs),(a*a).b


@lru_cache(maxsize=16384)
def speeds(xl,xr,yl,yr):
    lower=e.velocity(point(xr),point(yl)).a
    upper=e.velocity(point(xl),point(yr)).b
    return (max(lower,e.SPEED.a),min(upper,e.SPEED.b)),(
            e.velocity(point(yr),point(xl)).a,e.velocity(point(yl),point(xr)).b)


def merge(result,key,ranges):
    if key not in result:
        result[key]=ranges
    else:
        result[key]=[(min(a,c0),max(b,d)) for (a,b),(c0,d) in
                     zip(result[key],ranges,strict=True)]


def tile(index):
    if e.SOURCE["files"]["frequencies.json"]!="d1020af4d828781eee848526b3c5ab5b1d3ce8c8c47f4f40297a3d83c4c38fcd":
        raise ValueError("original table")
    left,right=divmod(index,8)
    ycut=e.clip()
    a0,b0=h.cell(e.A,left,8),h.cell(e.H,right,8)
    stack=[(0,h.cell(e.X,i,8),h.cell(ycut,j,8),a0,b0)
           for i,j in product(range(8),repeat=2)]
    best=dict.fromkeys(TARGET,0)
    boxes={}
    discarded=visited=remaining=stopped=0
    while stack:
        d,x,y,a,b=stack.pop()
        visited+=1
        size=16**(e.DEPTH-d)
        data=e.masses(x.a,x.b,y.a,y.b)
        if data is None:
            discarded+=size
            continue
        g,alpha,fa,fb=data
        first=h.scales([envelope(0,x.a,x.b,a.a,a.b)],fa,0)
        second=h.scales([envelope(1,y.a,y.b,b.a,b.b)],fb,1)
        f1,f2=first[0][2],second[0][2]
        vals=h.rates(g,alpha,first,second)
        candidates=[(law,key) for law in TARGET for key,l in LOW.items()
                    if vals[law]*l.denominator>=U*l.numerator]
        refine=(d<4 and bool(candidates)) or any(vals[k]>t for k,t in TARGET.items())
        go=refine and d<e.DEPTH and visited<LIMIT
        # Coarse projections include their whole cell. The final projection
        # uses all descendants, retaining a coarse leaf on resource exhaustion.
        levels=[j for j in LEVELS if (j==d<4 or (not go and (j>d or j==4)))]
        if candidates and levels:
            base=[(v.a,v.b) for v in (x,y,a,b)]+list(speeds(x.a,x.b,y.a,y.b))
            for law,key in candidates:
                power=h.up(vals[law]*(U-f1-f2),U)
                spin=tracking(power,f1,f2,LOW[key])
                for depth in levels:
                    merge(boxes,f"{8*2**depth}/{law}/{key}",base+[(v,U) for v in spin])
        if go:
            halves=[[h.cell(v,j,2) for j in (0,1)] for v in (x,y,a,b)]
            stack.extend((d+1,*z) for z in product(*halves))
        else:
            remaining+=size
            stopped+=int(refine)
            best={k:max(best[k],vals[k]) for k in best}
    if discarded+remaining!=64*16**e.DEPTH:
        raise ArithmeticError("tile coverage")
    return dict(velocity_excluded=discarded,kept=remaining,visited=visited,
                stopped=stopped,upper96=best,ranges96=boxes)


def score():
    data,ids=collect("j0651-hermes-conditions",e.GRID,lambda v:v["sources"]==SOURCE)
    rows=[v["row"] for v in data.values()]
    if sum(v["velocity_excluded"]+v["kept"] for v in rows)!=(8*2**e.DEPTH)**4:
        raise ArithmeticError("coverage")
    log=io.StringIO()
    suite=unittest.defaultTestLoader.loadTestsFromName(__package__+".test_conditions")
    run=unittest.TextTestRunner(stream=log).run(suite)
    if not run.wasSuccessful():
        raise ValueError(log.getvalue())
    boxes={}
    for row in rows:
        for key,z in row["ranges96"].items():
            merge(boxes,key,z)
    best={k:max(v["upper96"][k] for v in rows) for k in TARGET}
    demo=example()
    state=demo["state"]
    direct=h.audit(state,h.a.exact(state),h.box("spectra",2),"profile",demo["spin"])
    if direct["interval96"]!=demo["interval96"] or min(best.values())<demo["interval96"][1]:
        raise ArithmeticError("direct sum")
    values=state[:4]+[demo["k1"],demo["k2"]]+[demo["spin"]]*3
    if len(boxes)!=len(LEVELS)*len(TARGET)*len(LOW) or any(
            not a/U-1.e-10<=v<=b/U+1.e-10 for z in boxes.values()
            for (a,b),v in zip(z,values,strict=True)):
        raise ArithmeticError("control outside necessary bounds")
    return dict(inputs=ids,sources=SOURCE,tests=run.testsRun,unit=U,
                visited=sum(v["visited"] for v in rows),stopped=sum(v["stopped"] for v in rows),
                upper96=best,upper={k:v/U for k,v in best.items()},
                margins={k:dict(rounded_one=float(NARROW-F(v,U)),
                                graph_one=float(h.band("eclipses",1)[0]-F(v,U)),
                                central=float(h.CLOCKS["eclipses"][0]-F(v,U)))
                         for k,v in best.items()},
                direct=direct,ranges96=boxes,columns=KEYS,
                ranges={key:{k:[a/U,b/U] for k,(a,b) in zip(KEYS,z,strict=True)}
                        for key,z in sorted(boxes.items())})


if __name__=="__main__":
    action,*args=sys.argv[1:]
    if action=="score":
        evidence("summary",score())
    elif action=="tile":
        i=int(args[0])
        evidence("reading",dict(parameters=dict(tile=i),sources=SOURCE,row=tile(i)))
    else:
        raise ValueError(action)
    verdict("diagnostic")
