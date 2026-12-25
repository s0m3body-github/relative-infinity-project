"""Separated scattering maps. Each station is loaded by a prepared local sample."""
from fractions import Fraction as F
from functools import lru_cache
from math import asin,pi,sin,sqrt,cos,fsum
from . import queries, deadline, barrier
from ..reflector.batch import run, tests

HERE = queries.HERE
FILES = deadline.FILES+queries.FILES+[HERE/f for f in ("queries.py","deadline.py",
    "test_courier.py","courier-protocol.md","courier-push.json","observer-queries.json")]
GS,G,DELTA,_ = deadline.config(1024)
N = len(GS)
SELECT = queries.EXPECTED[3072]
MODES = ("short","padded","gray")
ALPHA = asin(sqrt(3/8))
M = 16/3
CONTROLS = ("positive","plus5","plus6","alt6","aligned","missing","silent","unplug","tie")
PARTS = ["tests","controls",*MODES]+[f"rank-{i}" for i in range(48)]


def sample(r,error):
    return GS[r]+error*DELTA/4


@lru_cache(None)
def layout(mode):
    count = [0]*9
    table = []
    for k,j in enumerate(range(1,N) if mode=="gray" else SELECT):
        lane = queries.lane(j) if mode=="gray" else 0
        sign = (-1)**count[lane]
        count[lane] += 1
        table.append((j,lane,sign,-16*(k if mode=="short" else j-1)))
    return table


def terminal(mode):
    return 2*(26-layout(mode)[-1][-1])+32


def ratio(s,g):
    return (8/3)*sin(ALPHA+pi*float(s-g)/6)**2


def delay(s,g):
    return barrier.duration(1.,ratio(s,g)-1.)


def turn(test,j,sign):
    if test=="silent" or (test=="missing" and j==SELECT[-1]):
        return 0.
    if test=="aligned":
        return sign*90.+6
    if test=="alt6":
        return sign*96.
    return dict(positive=90.,plus5=95.,plus6=96.,tie=95.625).get(test,sign*90.)


def fraction(dt):
    # Integrated compact contact with relative speed 1/2.
    if dt<=-2:
        return 0.
    if dt>=2:
        return 1.
    return .5+dt/4+sin(pi*dt/2)/(2*pi)


def bits(r,mode):
    if mode=="gray":
        code = r^(r>>1)
        return [(code>>k)&1 for k in range(9)]
    w = queries.ordered(1024)[r]
    return [int(queries.c.bit(w.numerator,w.denominator,3072))]


def reduced(r,error,mode,test="normal",cut=None):
    s = sample(r,error)
    angle = [[] for _ in range(9 if mode=="gray" else 1)]
    active = []
    flags = []
    for j,k,sign,x in layout(mode):
        g = G[j-1]
        d = delay(s,g)
        if not d<16:
            flags.append("separation")
        if ratio(s,g)>1:
            centre = 2*(26-x)+d
            active.append(centre)
            part = 1. if cut is None else fraction(cut-centre)
            angle[k].append(turn(test,j,sign)*part)
    if any(b-a<=4 for a,b in zip(active,active[1:])):
        flags.append("overlap")
    turns = [fsum(x) for x in angle]
    pop = [sin(pi*t/180)**2 for t in turns]
    if test=="unplug":
        pop = [0.]*len(pop)
    # A critical orbit has no exit. Do not use a rounded value there.
    outcome = [None if abs(v-.5)<1.e-12 else int(v>.5) for v in pop]
    arrival = [None if y is None else float(terminal(mode)+18+barrier.duration(.5,2*p-1))
               for p,y in zip(pop,outcome)]
    if test=="normal" and cut is None and outcome!=bits(r,mode):
        flags.append("transfer")
    return dict(r=r,error=error,pop=pop,answer=outcome,centres=len(active),
                last=active[-1] if active else None,act=arrival,flags=flags)


def front(mode):
    latest = 0.
    last = -1.
    for j,k,sign,x in layout(mode):
        lo,hi = sample(j-1,1),sample(j,-1)
        g = G[j-1]
        latest = max(latest,delay(lo,g),delay(hi,g))
        last = max(last,2*(26-x)+delay(hi,g))
    # Symmetric cut challenges on both sides, using the worst allowed last sample.
    j = layout(mode)[-1][0]
    tests_at_cut = [reduced(j,-1,mode,cut=last+t) for t in (-.25,0.,.25,2.)]
    good = [item["answer"]==bits(j,mode) for item in tests_at_cut]
    return dict(mode=mode,latest_exit=10+latest,centre=last,last_tag=last+2,
                critical_rank=j,cuts=tests_at_cut,output=terminal(mode),decision=terminal(mode)+1,
                flags=[] if latest<16 and good==[False,False,True,True] else ["cut"])


def controls():
    out = {k:reduced(352,0,"short",k) for k in CONTROLS}
    out["unplug"] = reduced(317,0,"short","unplug")
    out["silent"] = reduced(317,0,"short","silent")
    expected = dict(positive=0,plus5=0,plus6=1,alt6=0,aligned=1,missing=1,silent=0,unplug=0,tie=None)
    return dict(data=out,flags=[k for k,r in out.items() if r["answer"]!=[expected[k]]])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_courier")
    if part=="controls":
        return controls()
    if part in MODES:
        return front(part)
    data = {}
    for mode in MODES:
        items = []
        for r in range(int(part.split("-")[1]),N,48):
            samples = [reduced(r,e,mode) for e in (-1,0,1)]
            for a in samples:
                if a["flags"]:
                    return dict(flags=[a])
            items.append([r,samples[1]["answer"],[s["last"] for s in samples]])
        data[mode] = items
    return dict(results=data,flags=[])


def review(rows):
    flags,summary = [],{}
    for mode in MODES:
        data = sorted(t for z in rows.values() for t in z.get("results",{}).get(mode,[]))
        last = max(s for r,_,times in data for s in times if s is not None)
        if [z[0] for z in data]!=list(range(N)) or abs(last-rows[mode]["centre"])>1.e-9:
            flags.append(mode)
        answers = {tuple(b) for _,b,_ in data}
        if len(answers)!=(N if mode=="gray" else 2):
            flags.append([mode,"words"])
        summary[mode] = dict(records=len(answers),latest=last,channels=len(layout(mode)))
    return dict(table=summary,flags=flags)


if __name__=="__main__":
    run("observer-courier",PARTS,FILES,evaluate,review)
