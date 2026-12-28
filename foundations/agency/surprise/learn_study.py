"""An exact calibration budget, with separate blind and broken-link controls."""
from fractions import Fraction as F
from itertools import product

from . import learn as l
from .batch import submit, tests

RISKS = (F(0), F(1,10000), F(1,1000), F(1,100), F(1,10))
GRID = list(product(l.MODES, RISKS))
PARTS = [f"l{i}" for i in range(len(GRID))]
SUITES = ("route", "call", "offer", "shapes", "learn")


def evaluate(k):
    if k=="tests":
        return tests(*[__package__+".test_"+s for s in SUITES])
    mode, risk = GRID[int(k[1:])]
    lo, hi = l.regimes(mode)
    blind, _ = l.solve(mode, 0, risk)
    ceiling = (l.stop(mode, lo)[0]+l.stop(mode, hi)[0])/2
    rows, flags = [], []
    previous = blind
    for budget in range(9):
        value, tree = l.solve(mode, budget, risk)
        stats = [l.forward(tree, mode, x, risk) for x in (lo, hi)]
        score, uses, live = [sum(pair)/2 for pair in zip(*stats)]
        frozen = sum(l.forward(tree, mode, x, risk, True)[0] for x in (lo, hi))/2
        shuffle = l.solve(mode, budget, risk, True)[0]
        if not (score==value and 1-live==uses*risk and previous<=value<=ceiling
                and frozen<=blind==shuffle):
            flags.append(budget)
        previous = value
        rows.append(dict(score=str(value), uses=str(uses), survival=str(live),
                         broken=str(frozen), tree=l.trace(tree)))
    held = {}
    for step in (1, 2, 3):
        x = lo+(hi-lo)*step/4
        held[str(x)] = [str(l.forward(policy, mode, x, risk)[0])
                        for policy in (tree, l.solve(mode,0,risk)[1])]
    one = l.solve(mode,1,F(0))[0]
    return dict(flags=flags, mode=mode, risk=str(risk), blind=str(blind), ceiling=str(ceiling),
                one_cost=str(1-blind/one), grid=rows, held=held)


def review(rows):
    return dict(flags=[k for k in PARTS if rows[k]["flags"]], tests=rows["tests"]["tests"],
                budgets=sum(len(rows[k]["grid"]) for k in PARTS),
                gain={k:str(F(rows[k]["grid"][-1]["score"])-F(rows[k]["blind"])) for k in PARTS})


if __name__=="__main__":
    submit("learning", PARTS, ["acquisition-plan.md", "compression-plan.md", "demand.json",
           "offer.py", "learn.py", "shapes.py", "demand.py", "relay.py",
           *["test_"+s+".py" for s in SUITES],
           *["../lifetime/"+s+".py" for s in ("cell","mark","forward","planner")]], evaluate, review)
