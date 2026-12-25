"""Certify a finite-energy meter with gain error and unknown reference direction."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import json
from math import asin, ceil, cos, degrees, floor, pi, radians, sin
from pathlib import Path
from ..reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("phase-protocol.md","phase-push.json","test_alignment.py",
                                 "observer-phase.json","observer-geometry.json")]
PARTS = [f"sector-{i}" for i in range(18)]+["meter-0","meter-4","meter-5","s","tests"]
EPS = Q(1,100)
TICK = Q(1,10**7)


def atan_bounds(d):
    # The alternating series for atan(1/d) after 18 and 19 terms.
    lo = sum(Q((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(18))
    return lo,lo+Q(1,37*d**37)


@lru_cache(None)
def pi_bounds():
    a,b = atan_bounds(5)
    c,d = atan_bounds(239)
    lo,hi = Q("3.141592653589793238"),Q("3.141592653589793239")
    if not lo<16*a-4*d<16*b-4*c<hi:
        raise ArithmeticError("Machin enclosure")
    return lo,hi


def partial(x,n):
    term = total = Q(1)
    for k in range(1,n+1):
        term *= -x*x/((2*k-1)*2*k)
        total += term
    return total


@lru_cache(1024)
def enclose_cos(d):
    d = Q(d)
    if not 0<=d<=180:
        raise ValueError("use a folded angle")
    if d>90:
        a,b = enclose_cos(180-d)
        return -b,-a
    lo,hi = pi_bounds()
    return partial(hi*d/180,13),partial(lo*d/180,14)


def distance(n,alpha):
    return abs((20*n-alpha+180)%360-180)


def arc(n,alpha,gain=True,uncertainty=0):
    d = distance(n,Q(alpha))
    radius = (Q(n,5) if gain else 0)+uncertainty
    return max(0,d-radius),min(180,d+radius)


def interval(n,alpha,gain):
    d,e = arc(n,alpha,gain)
    return 1-float(enclose_cos(d)[1]),1-float(enclose_cos(e)[0])


def direct(n,alpha,gain):
    # Check independently by finding extrema on the original, unfolded arc.
    r = .2*n if gain else 0.
    l,h = 20*n-alpha-r,20*n-alpha+r
    points = [l,h]+[180*i for i in range(ceil(l/180),floor(h/180)+1)]
    values = [1-cos(radians(x)) for x in points]
    return min(values),max(values)


def gap_bounds(a,b,alpha,gain=True):
    # Signed gap from upper end of the lower-energy label to lower end of the next.
    x,y = enclose_cos(arc(a,alpha,gain)[1])
    u,v = enclose_cos(arc(b,alpha,gain)[0])
    return x-v,y-u


def classify(reading,bounds):
    return [i for i,(l,h) in enumerate(bounds) if l-.01<=reading<=h+.01]


def score(alpha,gain):
    bounds = [interval(n,alpha,gain) for n in range(18)]
    check = max(abs(x-y) for n,z in enumerate(bounds)
                for x,y in zip(z,direct(n,alpha,gain),strict=True))
    order = sorted(range(18),key=lambda n:distance(n,alpha))
    gaps = [(*gap_bounds(a,b,alpha,gain),a,b) for a,b in zip(order,order[1:])]
    lo,hi,a,b = min(gaps)
    overlaps = [[i,j] for i,j in combinations(range(18),2)
                if max(bounds[i][0],bounds[j][0])-min(bounds[i][1],bounds[j][1])<=.02]
    return dict(boundaries=bounds,gap=max(0.,float(lo)),signed=float(lo),pair=[a,b],
                separable=bool(lo>2*EPS),overlaps=overlaps,independent=check,
                gap_bracket=[float(lo),float(hi)])


def meter(alpha):
    data = json.loads((HERE/"observer-phase.json").read_bytes())["results"]
    nominal,robust = score(alpha,False),score(alpha,True)
    targets = {0:(0.,0.),4:(.036302,.024234),5:(.030269,.018595)}
    flags = []
    for audit,want in zip((nominal,robust),targets[alpha],strict=True):
        if abs(audit["gap"]-want)>=.000002 or audit["independent"]>=1.e-12:
            flags.append("angular interval")
    if robust["separable"]!=(alpha==4):
        flags.append("robustness")
    meter_error = 0.
    def output(n,name):
        return data[f"a{alpha}-n{n}"]["data"][name]["fine"]["shots"][0]["energy"]
    for n,(l,h) in enumerate(robust["boundaries"]):
        for name in ("nominal","low","high","random"):
            value = output(n,name)
            meter_error = max(meter_error,l-value,value-h)
    if meter_error>=1.e-8:
        flags.append("trajectory outside family")
    adverse = [output(n,"low") for n in (9,10)]
    common = sum(adverse)/2
    if alpha==5 and abs(adverse[0]-adverse[1])>.02:
        flags.append("minus one percent")
    return dict(nominal=nominal,robust=robust,excess=meter_error,low=adverse,
                midpoint=common,candidates=classify(common,robust["boundaries"]),flags=flags)


def constraints(cell):
    # At the midpoint the neighbouring folded angles have opposite slopes.
    center = 10*cell+5
    order = sorted(range(18),key=lambda n:distance(n,center))
    pairs = []
    for a,b in zip(order,order[1:]):
        x = distance(a,center)+.2*a
        y = distance(b,center)-.2*b
        sense = distance(b,center+1)-distance(b,center)
        if distance(a,center+1)-distance(a,center)!=-sense:
            raise ValueError("nonalternating slopes")
        pairs.append((a,b,sense,sin(radians((x+y)/2)),(y-x)/2))
    return center,pairs


def window(center,pairs,epsilon):
    # Solve all signed adjacent-gap constraints in the cell.
    left,right = center-5.,center+5.
    for a,b,sense,s,h in pairs:
        if epsilon>=s:
            return center+5.,center-5.
        crossing = center+sense*(degrees(asin(epsilon/s))-h)
        if sense>0:
            left = max(left,crossing)
        else:
            right = min(right,crossing)
    return left,right


def certify(pairs,x,sense,expected):
    intervals = [gap_bounds(a,b,x) for a,b,k,_,_ in pairs if k==sense]
    if expected:
        return all(l>2*EPS for l,h in intervals)
    return any(h<=2*EPS for l,h in intervals)


def sector(index):
    center,pairs = constraints(index)
    left,right = window(center,pairs,.01)
    flags = []
    # The analytic window uses floating point. Recheck both sides with rationals.
    if left<right:
        ll,lh = (floor(left/TICK)-1)*TICK,(ceil(left/TICK)+1)*TICK
        rl,rh = (floor(right/TICK)-1)*TICK,(ceil(right/TICK)+1)*TICK
        cert = (center-5<ll<lh<rl<rh<center+5 and certify(pairs,ll,1,False)
                and certify(pairs,lh,1,True) and certify(pairs,rl,-1,True)
                and certify(pairs,rh,-1,False))
        endpoints = [float(x) for x in (ll,lh,rl,rh)]
    else:
        pivot = round(min(center+5,max(center-5,(left+right)/2))/TICK)*TICK
        cert = (certify(pairs,pivot,1,False) and certify(pairs,pivot,-1,False))
        endpoints = [float(pivot)]
    if not cert:
        flags.append("window certificate")
    # Exploratory maximin direction in this cell, independent of the trial results.
    lo,hi = 0.,.1
    for _ in range(50):
        mid = (lo+hi)/2
        a,b = window(center,pairs,mid)
        if a<b:
            lo = mid
        else:
            hi = mid
    a,b = window(center,pairs,lo)
    optimum = (a+b)/2
    sample = round(optimum/TICK)*TICK
    lower = min(gap_bounds(a,b,sample)[0] for a,b,_,_,_ in pairs)
    # A rising and a falling gap bound the maximin gap at any angle in the sector.
    upper = max(min(gap_bounds(a,b,sample)[1] for a,b,k,_,_ in pairs if k==sign)
                for sign in (-1,1))
    return dict(index=index,left=left,right=right,works=left<right,rational_checks=endpoints,
                angle=float(sample),max_gap_bracket=[float(lower),float(upper)],
                calibrated_half_width=max(0.,(right-left)/2),flags=flags)


def second_channel():
    def bounds(n):
        low,high = 39.6*n,40.4*n
        points = [low,high]+[90+180*i for i in range(-1,4) if low<=90+180*i<=high]
        ys = [sin(pi*sin(radians(d))/3) for d in points]
        return min(ys),max(ys)
    values = [bounds(n) for n in range(9)]
    gap,i,j = min((max(l1,l2)-min(h1,h2),i,j) for i,(l1,h1) in enumerate(values)
                   for j,(l2,h2) in enumerate(values) if j>i)
    return dict(intervals=values,gap=max(gap,0.),pair=[i,j],robust=gap>.02,flags=[])


def evaluate(part):
    if part=="s":
        return second_channel()
    if part=="tests":
        return tests(__package__+".test_alignment")
    kind,index = part.split("-")
    return (sector if kind=="sector" else meter)(int(index))


def review(rows):
    cells = [rows[f"sector-{n}"] for n in range(18)]
    best = max(cells,key=lambda x:x["max_gap_bracket"][0])
    widest = max(cells,key=lambda x:x["calibrated_half_width"])
    local = cells[0]
    return dict(working=[x["index"] for x in cells if x["works"]],sector_zero=local,
                tolerance_at_four=min(4-local["left"],local["right"]-4),
                global_lower=best["max_gap_bracket"][0],
                global_upper=max(x["max_gap_bracket"][1] for x in cells),
                best=best,widest=widest,flags=[])


if __name__=="__main__":
    run("observer-alignment",PARTS,FILES,evaluate,review)
