"""An exact rational check on a specified neighbourhood of the fitted linear detector."""
from fractions import Fraction as F
from pathlib import Path
import math
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from .review import read,HERE
from . import information as info

M = 256
BUDGET = F(1,20)


def numbers(v):
    return [F(str(a)) for a in v]


def coeffs(v):
    a,b,c,d = [numbers(y) for y in v]
    return [[(u+w)/2,(u-w)/2,h-(u+w)/2] for u,h,w in zip(a,b,c,strict=True)]


def phase(j):
    quadrant,i = divmod(j,M)
    x,y = F(M*M-i*i,M*M+i*i),F(2*M*i,M*M+i*i)
    for _ in range(quadrant):
        x,y = -y,x
    return x,y


def verify(c):
    points = [phase(i) for i in range(4*M)]
    values = [[centre+a*x+b*y for centre,a,b in c] for x,y in points]
    y = np.array(values,float)
    # Every quadrant uses t = tan(theta/2) in [0,1]. Its maximum angular
    # distance to the nearest included point is 1/M since dtheta/dt <= 2.
    margin = max(abs(a)+abs(b) for _,a,b in c)/M
    pack = info.cover(y,1+float(BUDGET)+1.e-7)["packing"]
    groups = info.cover(y,1-float(BUDGET+margin)-1.e-7)["partition"]
    # Recheck both witnesses using rational arithmetic only.
    if sorted(i for g in groups for i in g)!=list(range(4*M)):
        raise ArithmeticError("missing phase")
    separation = min(max(abs(v-w) for v,w in zip(values[i],values[j],strict=True))
                     for k,i in enumerate(pack) for j in pack[:k])
    worst = F(0)
    for group in groups:
        for j in range(len(c)):
            column = [values[i][j] for i in group]
            worst = max(worst,(max(column)-min(column))/2)
    if separation<=2*(1+BUDGET) or worst+margin+BUDGET>1:
        raise ArithmeticError("failed rational check")
    return dict(packing=pack,partition=groups,classes=[len(pack),len(groups)],
                bits=[info.bits(len(pack)),info.bits(len(groups))],
                minimum_distance=str(separation),radius=str(worst),angular_allowance=str(margin),
                distance_after_error=float(separation-2*BUDGET),error_cap=float(worst+margin+BUDGET))


def evaluate():
    data = read("first-memory")
    if data["phase"]!=["0","8","16","24"] or data["resolution"]!=["16","32","64"]:
        raise ArithmeticError("unexpected calibration order")
    co = [coeffs(v) for v in data["groups"]["linear"]["values"]]
    c = co[-1]
    steps = [max(sum(abs(x-y) for x,y in zip(a,b,strict=True)) for a,b in zip(test,c,strict=True))
             for test in co]
    bounds = {}
    for j,t in enumerate(data["times"]):
        _,a,b = c[j]
        r2 = a*a+b*b
        count = math.ceil(math.sqrt(float(r2)))
        if not (count-1)**2<r2<=count**2:
            raise ArithmeticError("uncertain scalar minimum")
        bounds[str(t)] = dict(single=count,single_bits=info.bits(count),sequence=verify(c[:j+1]))
    return dict(inputs=sha(HERE/"first-memory.json"),code=sha(Path(__file__)),M=M,
                coefficients=[[str(x) for x in row] for row in c],delta=str(BUDGET),
                grid_changes=[float(v) for v in steps],all_grids_in_budget=bool(max(steps)<=BUDGET),
                bounds=bounds)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
