"""Exclude premature isolation by covering the continuously changing pair."""
from functools import lru_cache
from math import cos,pi,acos
import numpy as np
from scipy.optimize import brentq
from . import program as p, queries, courier as c
from .isolation_margin import U,PI,up
from .reliability import trig
from ..reflector.batch import run, tests

HERE = p.HERE
FILES = p.FILES+[HERE/f for f in ("program.py","test_cut.py","cut-protocol.md",
    "cut-push.json","observer-program.json","observer-custody.json")]
PARTS = ["tests","end"]+[f"slice-{i}" for i in range(44)]
Z = 10**12
PERIOD = 27*Z//2
GUARD = 10000
LAST = 352


def offset(a,b):
    # A lower bound in 10^-12 angle-factor units, within two ticks.
    d = abs((a+180*b)%(360*b)-180*b)
    if d==0:
        return 15*Z//100
    if d==90*b:
        return Z//4
    if d==180*b:
        return 35*Z//100
    v = min(d,180*b-d)
    lo = trig(v*PI[0]//(180*b),False)[0]
    hi = trig(up(v*PI[1],180*b),False)[1]
    if d>90*b:
        lo,hi = -hi,-lo
    low = (5*U-2*hi)*Z//(20*U)
    high = up((5*U-2*lo)*Z,20*U)
    if not 0<=high-low<=2:
        raise ArithmeticError("trig precision")
    return low


def position(r,n):
    s = queries.ordered(1024)[r]
    return offset(360*n*s.numerator-4*s.denominator,s.denominator)


@lru_cache(None)
def challenges():
    ref = p.reference(LAST)
    stops = sorted(set(range(20))|{35,36,72,91,108,3072}|
                   set(int(i) for i in np.flatnonzero(ref)[::6]))
    values = np.array([[position(r,n) for r in range(p.N)] for n in stops],dtype=np.int64)
    return stops,values,ref[stops]


def transition(j):
    sign = p.ORIENT[j-1]
    return 9-p.ORIENT@sign,p.ORIENT[:,queries.lane(j)]*sign[queries.lane(j)]


def cover(j):
    stops,values,reference = challenges()
    init,slope = transition(j)
    base = values+init*Z
    cutoff = offset(1041074,100000)
    pending = [(0,(199 if j==LAST else 200)*Z//100)]
    witnesses,unresolved = [],[]
    while pending and len(witnesses)+len(unresolved)<256:
        a,b = pending.pop()
        mid = (a+b)//2
        d = abs((base+mid*slope+PERIOD//2)%PERIOD-PERIOD//2)
        wrong = (np.count_nonzero(d<cutoff,axis=1)%2)!=reference
        radii = np.where(wrong,np.min(abs(d-cutoff),axis=1)-GUARD,-1)
        k = int(np.argmax(radii))
        margin = int(radii[k])
        if margin<=0:
            unresolved.append([a,b])
            continue
        lo,hi = max(a,mid-margin),min(b,mid+margin)
        if lo>a:
            pending.append((a,lo))
        if hi<b:
            pending.append((hi,b))
        witnesses.append([lo,hi,stops[k],int(reference[k])])
    return dict(station=j,witnesses=sorted(witnesses),unresolved=unresolved+pending)


def end():
    ref = p.reference(LAST)
    cutoff = offset(1041074,100000)
    positive = [(position(LAST,n),n) for n in range(p.H+1) if ref[n]]
    largest,n = max(positive)
    lower,upper = (cutoff-largest-2)/Z,(cutoff-largest+2)/Z
    centre = c.front("gray")["centre"]
    def time(loss):
        return centre+brentq(lambda dt:1+cos(pi*c.fraction(dt))-loss,0.,2.)
    probes = []
    for loss,answer in ((upper+1.e-7,0),(lower-1.e-7,1)):
        f = c.sample(LAST,-1)
        retained = p.isolated(f)
        retained[queries.lane(LAST)] *= 1-loss
        angle = p.read(retained,p.advance(n)[:,n:n+1])[LAST,0]
        direct = p.endgame(float(angle))
        probes.append(dict(loss=loss,time=time(loss),expected=answer,**direct))
    gap = abs(20*n*float(c.GS[LAST])-4)
    gap = abs((gap+180)%360-180)
    a = time(upper)
    b = time(lower-1.e-8)
    ok = 0<lower<=upper<.01 and b<centre+2 and all(
        max(abs(v+s["expected"]) for v in s["target"])<1.e-5 for s in probes)
    return dict(rank=LAST,stop=n,angle=gap,edge=[lower,upper],centre=centre,
                interval=[a,b],offsets=[a-centre,b-centre],probes=probes,flags=[] if ok else ["late"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_cut")
    if part=="end":
        return end()
    rows = [cover(j) for j in range(1+int(part.split("-")[1]),LAST+1,44)]
    return dict(data=rows,flags=[v["station"] for v in rows if v["unresolved"]])


def review(rows):
    a = [z for r in rows.values() for z in r.get("data",[])]
    missing = []
    for row in a:
        right = 0
        for lo,hi,n,correct in row["witnesses"]:
            if lo>right:
                missing.append(row["station"])
            right = max(hi,right)
        if right<(199 if row["station"]==LAST else 200)*Z//100:
            missing.append(row["station"])
    if sorted(z["station"] for z in a)!=list(range(1,LAST+1)):
        missing.append(0)
    return dict(ticks=Z,cells=sum(len(v["witnesses"]) for v in a),
                unresolved=sum(len(v["unresolved"]) for v in a),flags=sorted(set(missing)))


if __name__=="__main__":
    run("observer-cut",PARTS,FILES,evaluate,review)
