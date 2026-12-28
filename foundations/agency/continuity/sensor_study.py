"""Check every corner and test extra noise levels against the full enumeration."""
from fractions import Fraction as F

from .batch import BODY, plain, submit, tests
from . import sensor as s

PARTS = ["knots"]+[f"n{i}" for i in range(21)]


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_sensor")
    if k=="knots":
        rows = [s.reading(x) for x in s.corners()]
        return plain(dict(flags=[r for r in rows if r["flags"]],knots=rows))
    return plain(s.reading(F(int(k[1:]),40)))


def review(rows):
    return dict(flags=[k for k in PARTS if rows[k]["flags"]], tests=rows["tests"]["tests"],
                corners=rows["knots"]["knots"],example=rows["n16"])


if __name__=="__main__":
    submit("sensor", PARTS, [*BODY,"replacement-plan.md","sensor.py","test_sensor.py"],
           evaluate, review)
