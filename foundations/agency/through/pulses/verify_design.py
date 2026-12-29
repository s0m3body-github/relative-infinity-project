"""Independent, solver-free check of the winning schedule and all exclusions."""
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

TARGET = (1,2,3,7)
LIMIT = F(69655,10**6)
NOISE = F(1,1000)


def witness(row, key):
    a,b = [{F(z):F(mass) for z,mass in part.items()} for part in row["pair"]]
    for part in (a,b):
        if any(z<F(1,4) or z>1 or v<=0 for z,v in part.items()) or sum(part.values())>1:
            raise ValueError("population")
    for k in key:
        x,y = (sum(z**k*v for z,v in part.items()) for part in (a,b))
        if abs(x-y)>2*NOISE:
            raise ValueError("incompatible with a single record")
    return abs(sum(a.values())-sum(b.values()))/2


def check_estimate(row):
    # Bound interpolation error on each chord by a global second derivative
    # bound times length squared divided by eight. No Bernstein code here.
    weights = list(map(F,row["weights"]))
    offset = F(row["offset"])
    margin = LIMIT-NOISE*sum(map(abs,weights))
    if abs(offset)>=margin:
        raise ValueError("blocked case")
    curvature = sum(k*(k-1)*abs(w) for k,w in zip(TARGET,weights,strict=True))
    def error(z):
        return abs(offset-1+sum(w*z**k for k,w in zip(TARGET,weights)))
    def bound(x,y,u,v,level):
        if max(u,v)+curvature*(y-x)**2/8<margin:
            return 1
        if max(u,v)>=margin or level>=32:
            raise ValueError("uncertified gap")
        z = (x+y)/2
        w = error(z)
        return bound(x,z,u,w,level+1)+bound(z,y,w,v,level+1)
    return bound(F(1,4),F(1),error(F(1,4)),error(F(1)),0)


def check():
    source = json.loads(Path(__file__).with_name("pulsedesign.json").read_text())
    rows = {tuple(b["times"]):b for trial in source["results"].values()
            for b in trial.get("bounds",[])}
    for key in combinations(range(1,13),4):
        lower = witness(rows[key],key)
        if lower!=F(rows[key]["lower"]) or (key!=TARGET and lower<=LIMIT):
            raise ValueError(key)
    return dict(times=list(TARGET),threshold=str(LIMIT),other_schedules=494,
                chords=check_estimate(rows[TARGET]))


if __name__=="__main__":
    print(check())
