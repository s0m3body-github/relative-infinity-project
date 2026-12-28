"""Independently check sparse observations and the value of block commitment."""
from fractions import Fraction as F
from .batch import submit, tests
from . import price

RATES = (F(0), F(1,8), F(1,2), F(3,4), F(7,8), F(31,32), F(1))
PROBES = [(q,p) for q in RATES[2:] for p in (F(1,2), F(3,4))]
GROUPS = [(q,h) for q in RATES for h in range(1,33,4)]
PARTS = [f"p{i}" for i in range(len(PROBES))]+[f"b{i}" for i in range(len(GROUPS))]


def evaluate(k):
    if k == "tests":
        return tests(__package__+".test_price")
    if k.startswith("p"):
        return price.disturbance(*PROBES[int(k[1:])])
    q, start = GROUPS[int(k[1:])]
    rows = [price.block_check(q, h, range(1, h+1)) for h in range(start, start+4)]
    return dict(cases=sum(r["cases"] for r in rows), flags=[r for r in rows if r["flags"]],
                rows=rows)


def review(rows):
    sample = [r for k in PARTS if k.startswith("b") for r in rows[k]["rows"]
              if r["q"] == "7/8" and r["h"] in (1, 2, 3, 8, 32)]
    return dict(flags=[k for k,r in rows.items() if r["flags"]], tests=rows["tests"]["tests"],
                probes=sum(rows[k]["cases"] for k in PARTS if k.startswith("p")),
                values=sum(rows[k]["cases"] for k in PARTS if k.startswith("b")),
                leak=rows["p5"]["leak"], sample=sample)


if __name__ == "__main__":
    submit("agency-priced", PARTS, ["price.py", "test_price.py"], evaluate, review)
