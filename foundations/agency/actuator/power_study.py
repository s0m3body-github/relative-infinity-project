"""Separate feasible histories from useful ones. Change only the payer."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

from .batch import plain, submit, tests
from .budget import Case, total
from .power import direct, fifth, replay
from .fourth import branch
from .meter import LEVELS, free

PARTS = [str(j)+str(f)+str(loop) for j,f,loop in product(LEVELS,(0,1,3),(0,1))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.actuator.test_power","foundations.agency.actuator.test_budget")
    j,f,loop = map(int,k)
    case = Case(j,f,loop)
    raw = direct(j,f,loop)
    old = json.loads(Path(__file__).with_name("motorcost.json").read_text())["results"]
    rows = {}
    for n,e,m in product(range(1,7),range(1,9),range(1,9)):
        z,t = (e,m),f"{e}{m}{n}"
        data = case.row(z,n)
        best = data["active"][0]
        if best!=F(raw(z,n,(1,1,1,1)), total(n)):
            raise ArithmeticError(("raw disagreement",k,t))
        if f and plain(data)!=old[k]["rows"][t]:
            raise ArithmeticError(("changed charge",k,t))
        if not (loop or f):
            clean = free(n,j,7)
            if (best!=clean["signed"]*data["oracle"]
                    or data["available"][0]!=clean["available"]*data["oracle"]):
                raise ArithmeticError("external factorization")
        possible = F(fifth(z,n,f),32*256**n)
        gap = best-data["available"][0]
        if not f and n==4 and gap!=branch(j,loop,z)[0]:
            raise ArithmeticError(("last switch",k,t))
        rows[t] = [possible,best,gap,data["active"][4],best-data["skip"][0]]
    return plain(dict(flags=[],rows=rows,replay=replay(case,(8,8),3),
                      switch=branch(j,loop,(1,3)) if not f else None))


def review(rows):
    report = {}
    for fee in "013":
        for loop in "01":
            cases = [(k,t,F(p),F(g)) for k in PARTS if k[1:]==fee+loop
                     for t,(p,_,g,_,_) in rows[k]["rows"].items()]
            report[fee+loop] = dict(possible=sum(p>0 for k,t,p,g in cases),
                before_five=sum(g>0 and not p for k,t,p,g in cases),
                useful=sum(g>0 for k,t,p,g in cases),reach=max((p,k,t) for k,t,p,g in cases),
                peak=max((g,k,t) for k,t,p,g in cases),
                first=min((int(t[2]) for k,t,p,g in cases if g>0),default=None))
    flags = []
    for k in PARTS:
        base = rows[k[0]+"0"+k[2]]["rows"]
        for t,row in rows[k]["rows"].items():
            if F(base[t][1])<F(row[1]):
                flags.append((k,t))
    return plain(dict(flags=flags,tests=rows["tests"]["tests"],cases=sum(
                 len(rows[k]["rows"]) for k in PARTS),report=report))


if __name__=="__main__":
    submit("motorpower",PARTS,["meter.py","budget.py","motorcost.json","chain-plan.md",
           "power.py","fourth.py","test_power.py","test_budget.py","issued/power-failures.txt",
           "issued/test_power.py.txt","issued/power_study.py.txt"],evaluate,review)
