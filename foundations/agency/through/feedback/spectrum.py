"""Fitted ordinary covariance control at the selected gap of two signs."""
from math import acos,pi,gcd
from struct import unpack
import json
from ..pulses.sleep import slope
from ..pulses.acquire import LEADS,PATH,digest
from .turns import average,windows,turn


def circular(v):
    n = len(v)
    b = [int(x>0) for x in v]*2
    measured = sum(turn(b,j,2) for j in range(n))/n
    total = sum(v)
    centered = [n*x-total for x in v]
    power = sum(x*x for x in centered)
    def angle(k):
        dot = sum(x*centered[(i+k)%n] for i,x in enumerate(centered))
        return acos(dot/power)
    return measured,(angle(2)-angle(4)/2)/pi if power else 0.


def summary(v):
    signs = [int(x>0) for x in v]
    actual = windows(signs,2)[0]
    cycle,fitted = circular(v)
    equal = sum(turn(signs,i,2) for i in range(len(v)-4))/(len(v)-4)
    return [actual,cycle,fitted,actual-.25,actual-fitted,abs(actual-.25),abs(actual-fitted),
            abs(equal-actual),abs(cycle-actual),v.count(0)/len(v)]


def differences(x,y,s,t,width):
    a,b = s.numerator*t.denominator,t.numerator*s.denominator
    a,b = a//gcd(a,b),b//gcd(a,b)
    levels = [a*sum(x[i:i+width])-b*sum(y[i:i+width]) for i in range(0,len(x),width)]
    return [j-i for i,j in zip(levels,levels[1:])]


def record(path,value):
    raw = path.read_bytes()
    if digest(raw)!=value["pack"]:
        raise ValueError("input")
    header,raw = raw.split(b"\n",1)
    h = json.loads(header)
    if tuple(h["labels"])!=LEADS or h["epoch"]!="N2" or h["edf"]!=value["edf"]:
        raise ValueError("calibration")
    s = list(map(slope,h["scales"]))
    slab = unpack("<80000h",raw)
    info = []
    observed = []
    # Order matches the registered averaging to allow an independent check.
    for start in (0,10000):
        for width in (10,20):
            for lead in (0,2):
                for i in (0,5000):
                    k = start+lead*20000+i
                    signal = differences(slab[k:k+5000],slab[k+20000:k+25000],
                                         s[lead],s[lead+1],width)
                    info.append((width,summary(signal)))
                    signs = [int(x>0) for x in signal]
                    observed.append([windows(signs,gap)[1] for gap in range(2,13)])
    return ([x for w in (10,20) for x in average(v for size,v in info if size==w)],
            average(observed))


def score(keys,root):
    summaries,ratios = zip(*(record(root/PATH/(key+".bin"),item) for key,item in keys))
    return dict(flags=[],rates=average(summaries),tests_by_gap=average(ratios))
