"""Distinguish a faulty write from a temporary change at the actuator."""
from fractions import Fraction as F

from .batch import plain, submit, tests
from .copy import experiment, sensor
from ..calibration.reset import HALF

MODES = {"f": "full", "j": "hit", "l": "life", "n": "mute"}
VALUES = (F(0), F(1, 4), HALF, F(4, 5), F(19, 20), F(499, 500), F(1))
CASES = {s+str(i)+str(a): (mode, u, a*HALF)
         for s, mode in MODES.items() for i, u in enumerate(VALUES) for a in range(3)
         if a == 0 or i != 6}
PARTS = list(CASES)


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.diagnosis.test_copy")
    mode, u, shared = CASES[k]
    result = {n: experiment(mode, u, n, shared) for n in range(1, 5)}
    flags = []
    m = sensor(mode, 0)[2]
    fault = (1-u*u)*(1-shared)*(1-sum(x*x for x in m))
    if result[2]["mismatch"] != fault:
        flags.append("contrast")
    if result[1]["diagnosis"] != HALF or result[1]["gain"]:
        flags.append("single")
    for n in range(2, 5):
        row = result[n]
        if not (row["diagnosis"] >= row["binary"] >= HALF
                and row["diagnosis"] >= result[n-1]["diagnosis"]):
            flags.append("order")
        if (row["gain"] > 0) != (u < 1 and shared < 1):
            flags.append("use")
    return plain(dict(flags=flags, mode=mode, u=u, shared=shared, result=result))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {}
    for key in ("f00", "f20", "f30", "f50", "f51", "f52", "n50"):
        report[key] = {n: {s: float(F(data[s])) for s in ("diagnosis", "binary", "gain", "setup")}
                       for n, data in rows[key]["result"].items()}
    for k in PARTS:
        if k.endswith("1"):
            for n in "1234":
                if F(rows[k]["result"][n]["gain"])*2 != F(rows[k[:-1]+"0"]["result"][n]["gain"]):
                    flags.append(["scaling", k, n])
    return dict(flags=flags, tests=rows["tests"]["tests"], settings=len(PARTS), examples=report)


if __name__ == "__main__":
    submit("faultcopy", PARTS, ["access-plan.md", "route.py", "copy.py", "test_copy.py"],
           evaluate, review)
