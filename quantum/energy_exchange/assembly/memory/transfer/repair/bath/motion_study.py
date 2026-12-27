"""An all-speed certificate, direct rational orbits, and detuning on both sides."""
from collections import Counter
from fractions import Fraction as F
from math import lcm
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .order_study import FILES as BASE, D
from . import motion as m, speed as s

FILES = [*BASE, *(D/f for f in ("order_study.py", "order.json", "motion.py", "speed.py",
                                 "test_motion.py", "test_speed.py")),
         f"rip_queue/studies/bath-motion.json", f"rip_queue/recipes/bath-motion-run.json",
         f"rip_queue/recipes/bath-motion-score.json"]
PARTS = ["tests", *("band"+str(j) for j in range(48)),
         *("period"+str(i) for i in range(1, 13)), *("shift"+str(i) for i in range(5, 15)),
         *("integer"+str(i) for i in range(-2, 8))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_motion", __package__+".test_speed")
    if part.startswith("band"):
        index = int(part[4:])
        return s.sweep(index*14, index*14+14)
    if part.startswith("period"):
        d = int(part[6:])
        L = lcm(d, 12)
        old = 2*lcm(d, 6)
        trials = {}
        for v in (F(1, d), F(-1, d)):
            data = {str(n): m.statistics(v, n) for n in sorted({12, L, 2*L, old})}
            assert data[str(2*L)]["fail"] == "0"
            if d % 3:
                assert data[str(L)]["fail"] == "0"
            trials[str(v)] = data
        return dict(den=d, common=L, previous=old, trials=trials, flags=[])
    if part.startswith("shift"):
        h = F(1, 2**int(part[5:]))
        return dict(shift=str(h), trials=[m.statistics(a+dv) for a in (F(0), F(1, 4))
                                          for dv in (-h, h)], flags=[])
    return dict(data=m.statistics(F(int(part[7:])), sample=999), flags=[])


def review(rows):
    bands = [rows["band"+str(i)] for i in range(48)]
    assert bands[0]["lo"] == 0 and bands[-1]["hi"] == 2*m.T
    assert all(a["hi"] == b["lo"] for a, b in zip(bands, bands[1:]))
    speeds = {F(v) for row in bands for v in row["survivors"]}
    assert all(F(i, 4) in speeds for i in range(8*m.T))
    table = []
    for d in range(1, 13):
        row = rows["period"+str(d)]
        data = row["trials"][str(F(1, d))]
        assert (F(data["12"]["fail"]) == 0) == (F(1, d) in speeds)
        table.append([d, data["12"]["fail"], data["12"]["sign"],
                      data[str(row["previous"])]["fail"], data[str(row["common"])]["fail"]])
    return dict(tests=rows["tests"]["tests"], candidates=sum(t["candidates"] for t in bands),
                walls=len(s.WALLS), constant_bad=sum(t["constant_bad"] for t in bands),
                survivors=len(speeds), denominators=dict(Counter(v.denominator for v in speeds)),
                periods=table, flags=[])


if __name__ == "__main__":
    run("bath-motion", PARTS, FILES, evaluate, review)
