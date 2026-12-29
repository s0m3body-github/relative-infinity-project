"""Independent delay choices, bounded observational errors and adverse pairs."""
from fractions import Fraction as F
from itertools import combinations
from .batch import submit,tests
from .design import fit

PARTS = [str(i) for i in range(32)]
ALL = tuple(range(1,13))
SCHEDULES = list(combinations(ALL,4))+[ALL]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.pulses.test_design")
    return dict(flags=[],bounds=[fit(schedule) for schedule in SCHEDULES[int(k)::len(PARTS)]])


def review(rows):
    flags = []
    data = {tuple(b["times"]):b for k in PARTS for b in rows[k]["bounds"]}
    if sorted(data)!=sorted(SCHEDULES):
        flags.append("missing schedule")
    def detail(key):
        z = data[key]
        return dict(times=list(key),low=float(F(z["lower"])),high=float(F(z["upper"])))
    four = SCHEDULES[:-1]
    best = min(four,key=lambda s:F(data[s]["upper"]))
    rivals = sorted((s for s in four if s!=best),key=lambda s:F(data[s]["lower"]))
    undecided = [list(s) for s in rivals if F(data[s]["lower"])<=F(data[best]["upper"])]
    if any(F(data[s]["upper"])<F(data[ALL]["lower"]) for s in four):
        flags.append("nesting")
    return dict(flags=flags,tests=rows["tests"]["tests"],schedules=len(four),
                best=detail(best),nearest=detail(rivals[0]),unresolved=undecided,
                first=detail(four[0]),doubling=detail((1,2,4,8)),complete=detail(ALL),
                widest=float(max(F(z["upper"])-F(z["lower"]) for z in data.values())))


if __name__=="__main__":
    submit("pulsedesign",PARTS,["design.md","design.py","test_design.py"],evaluate,review)
