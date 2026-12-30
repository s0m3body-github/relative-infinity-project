"""Independent enumeration, propagation through the gates and source audit."""
from fractions import Fraction
from itertools import product

from .batch import submit, tests
from .switch import natural, occupants, pointer

PARTS = list(map(str, range(10)))


def evaluate(part):
    if part == "tests":
        return tests(__package__ + ".test_switch")
    n = int(part)
    if n < 3:
        width = n+1
        bad = sum(pointer(abc, width) != (len(set(abc)) == 1)
                  for abc in product(range(2**width), repeat=3))
        return dict(flags=["sign"] if bad else [], width=width, triples=8**width)
    if n < 7:
        width, x = 2+(n-3)//2, (n-3) % 2
        a, b = occupants(width, x)
        faults = [k for k in ("latched", "reused", "redrawn") if a[k] != b[k]]
        if (a["switch"], b["switch"]) != (Fraction(1, 3), 0):
            faults.append("switch")
        series = []
        for j in range(9):
            p = Fraction(j, 8)
            vals = [p*t["switch"]+(1-p)*t["redrawn"] for t in (a, b)]
            if vals[0]-vals[1] != p/3:
                faults.append("drift")
            series.append(str(vals[0]-vals[1]))
        return dict(flags=faults, width=width, x=x, gaps=series,
                    values={k: [str(a[k]), str(b[k])] for k in a})
    return dict(flags=[], **natural(n-5))


def review(rows):
    return dict(flags=[], tests=rows["tests"]["tests"],
                triples=sum(rows[str(i)]["triples"] for i in range(3)),
                switched=[rows[str(i)] for i in range(3, 7)],
                source=[rows[str(i)] for i in range(7, 10)])


if __name__ == "__main__":
    submit("switch", PARTS, ["cut.py", "word.py", "switch.py", "test_switch.py",
                             "switch-plan.md"], evaluate, review)
