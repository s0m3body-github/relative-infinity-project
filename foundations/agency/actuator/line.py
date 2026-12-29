"""One body actuator, a possible external inversion, and one pickup orientation."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache

from ..probes.station import observed, tickets, WORDS, SIGNS, H, STATION, INPUT
from ..probes.latch import question, act, binary, cycle
from ..probes.freeze import A as START, center, GATES, published
from ..receipts.bridge import transit
from ..receipts.use import replay

GATE = (1,-1,-1,-1)
WORLDS = tuple(product((0,1),SIGNS,SIGNS,SIGNS))


@lru_cache(None)
def reply(b,gate,x,y):
    low = observed(gate,(x,y),tickets(H,b,False))
    if low!=observed(gate,(x,y),tickets(H,b,True)):
        raise ArithmeticError("preassigned error")
    return low


def record(b,gate,sent,world,passes=1):
    w,a,path,sensor = world
    x,u = sent
    launched = (a**passes)*u
    plus = reply(b,gate,x,path*launched)[w]
    return (1-STATION,STATION*(1-plus),STATION*plus)


def classes(b):
    labels = {k:set() for k in ("remote","positive","post","both","loop","all")}
    for world in WORLDS:
        w,a,path,sensor = world
        twin = w,-a,-path,-sensor
        all_rows = tuple(record(b,g,z,world) for g in product(SIGNS,repeat=4) for z in WORDS)
        if all_rows!=tuple(record(b,g,z,twin) for g in product(SIGNS,repeat=4) for z in WORDS):
            raise ArithmeticError("path")
        remote = tuple(record(b,GATE,z,world) for z in WORDS)
        twice = tuple(record(b,GATE,z,world,2) for z in WORDS)
        post = (remote,a*sensor*b)
        for label,sig in (("remote",remote),("positive",remote[2:]),("post",post),
                          ("both",(post,sensor*b)),("loop",(remote,twice)),("all",all_rows)):
            labels[label].add(sig)
    return {k:len(v) for k,v in labels.items()}


def pickup(c,polarity,r=STATION):
    return {0:1-r,-1:r*(1-c*polarity)/2,1:r*(1+c*polarity)/2}


def paired(c):
    # For equal actuator priors take the more likely orientation per complete record.
    answer = {}
    for case in ("live","same","paid","fresh","unrelated","trusted","command"):
        bins = {}
        for a,sensor,other in product(SIGNS,repeat=3):
            r = 1 if case=="live" else STATION
            first = sensor*a if case=="same" else sensor
            second = sensor*a
            if case=="trusted":
                first,second = 1,a
            if case=="fresh":
                second = other*a
            if case=="unrelated":
                second = sensor*other
            if case=="command":
                second = first
            for x,m in pickup(c,first,r).items():
                for y,n in pickup(c,second,r).items():
                    bins.setdefault((x,y),[F(0),F(0)])[int(a>0)] += m*n/8
        if sum(sum(pair) for pair in bins.values())!=1:
            raise ArithmeticError("mass")
        answer[case] = sum(max(pair) for pair in bins.values())
    if (answer["paid"]!=(1+(STATION*c)**2)/2 or answer["live"]!=(1+c*c)/2
            or answer["trusted"]!=(1+STATION*c)/2
            or any(answer[k]!=H for k in ("command","same","fresh","unrelated"))):
        raise ArithmeticError("orientation")
    return answer


def rerun(k,w,a,path):
    b = center(k)[1]
    def probability(key):
        return record(b,GATE,INPUT[key],(w,a,path,1))[2] if key!="-" else F(0)
    tally = [F(0)]*6
    for z,r in transit(START,1).items():
        for bit,s in binary(probability("D")):
            key = question(z,bit)
            tally[3+("-","D","M").index(key)] += r*s
            for state,h in transit(z,int(key!="-")).items():
                for flip,u in binary(probability(key)):
                    if u:
                        row = replay(state,1,H,False,act(state,bit^flip))
                        mass = r*s*h*u
                        tally[0] += mass*row[w]
                        tally[1] += mass*row[2]
                        tally[2] += mass
    tally[2] = 1-tally[2]
    return tuple(tally)


def frozen_check(k):
    grid = {}
    for w in (0,1):
        for a,path in WORDS:
            row = rerun(k,w,a,path)
            if row!=rerun(k,w,-a,-path):
                raise ArithmeticError("same outside, different launch")
            if w or a==path:
                if row!=cycle(k,w,"normal",True):
                    raise ArithmeticError("frozen program")
            grid[w,a,path] = row
    if grid[0,1,1]==grid[0,-1,1]:
        raise ArithmeticError("failed adverse")
    q = center(k)[0]
    scores = []
    for a in SIGNS:
        contrast = (1-q)*grid[0,a,1][0]+q*grid[1,a,1][0]
        scores.append(GATES*(contrast-F(published(k)["reference"])))
    if scores[1]!=F(published(k)["birth"]):
        raise ArithmeticError("old scale")
    return dict(records=grid,over_reference=scores,display=list(map(float,scores)))
