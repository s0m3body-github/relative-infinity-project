"""Sweep forward and reply calibration, including the exact boundary."""
from fractions import Fraction as F

from .batch import plain, submit, tests
from .station import check

PARTS = [str(i) for i in range(17)]


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.probes.test_station", "foundations.agency.odds.test_prior")
    p = F(int(k),16)
    grid = sorted({F(j,32) for j in range(33)} | {1/(1+2*p)})
    return plain(dict(flags=[],rows={b:check(p,b) for b in grid}))


def review(rows):
    points = [v for k in PARTS for v in rows[k]["rows"].values()]
    return dict(flags=[],tests=rows["tests"]["tests"],calibrations=len(points),
                trials=sum(v["count"] for v in points),crossed=sum(v["crossed"] for v in points))


if __name__ == "__main__":
    submit("probegate",PARTS,["test_station.py","../odds/test_prior.py"],evaluate,review)
