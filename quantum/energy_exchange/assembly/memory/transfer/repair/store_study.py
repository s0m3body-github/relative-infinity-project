"""Audit the local permutation, the independent probabilities and unconditional bounds."""
import json
from itertools import product
from math import comb
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .flight_study import FILES as BASE, D, SCALE
from . import store as s

FILES = [*BASE, *(D/f for f in ("flight_study.py", "flight.json", "store-plan.md",
                                 "store-push.json", "store.py", "test_store.py")),
         f"rip_queue/studies/repair-store.json", f"rip_queue/recipes/repair-store-run.json",
         f"rip_queue/recipes/repair-store-score.json"]
PARTS = ["tests", "large", *("depth"+str(i) for i in range(1, 6)),
         *(a+str(i) for a in "FP" for i in range(len(SCALE)))]


def exhaustive(n):
    states = blocked = 0
    for k in range(n+1):
        dim = s.size(n, k)
        for i, scratch in product(range(dim), range(8)):
            out = s.step(i, scratch, n, k)
            assert s.step(*out, n, k, inverse=True) == (i, scratch)
            states += 1
        for seq in product(range(8), repeat=n):
            index = 0
            for x in seq:
                index, check = s.step(index, x, n, k)
                if check:
                    break
            if sum(bool(x) for x in seq) <= k:
                assert not check
                assert s.unpack(index, n, k) == {j: v for j, v in enumerate(reversed(seq)) if v}
            else:
                assert check
                blocked += 1
    return dict(states=states, blocked=blocked, flags=[])


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_store")
    if part.startswith("depth"):
        return exhaustive(int(part[5:]))
    if part == "large":
        for k in range(109):
            seq = [1+i % 7 if i < k else 0 for i in range(108)]
            state = 0
            for x in seq:
                state, scratch = s.step(state, x, 108, k)
                assert scratch == 0
            assert s.step(state, 0, 108, k)[1] == seq[0]
            for x in reversed(seq):
                state, check = s.step(state, 0, 108, k, inverse=True)
                assert check == x
            assert state == 0
        return dict(wrap=s.step(s.pack({107: 5}, 108), 0, 108, 108), flags=[])
    i = int(part[1:])
    rate = SCALE[i]
    parity = part[0] == "P"
    v = s.audit(rate, parity)
    old = json.loads((D/"flight.json").read_text())["audit"]["table"][i]["active"][int(parity)]
    h = 7*(1-(1-2*rate)**4)/8
    err = max(abs(v["h"]-h), abs(v["table"][-1]["lo"]-old))
    for k, row in enumerate(v["table"]):
        mass = 1.
        for n in v["counts"]:
            mass *= sum(comb(n, j)*h**j*(1-h)**(n-j) for j in range(min(n, k)+1))
        err = max(err, abs(1-mass-row["overflow"]), row["lo"]-old, old-row["hi"])
    return dict(**v, error=err, flags=["store"] if err > 1e-10 else [])


def review(rows):
    assert rows["large"]["wrap"] == [0, 5]
    witness = rows["F2"]["loose"]["same"]
    assert witness["common"] < 468 and witness["overflow"] <= .001
    return dict(tests=rows["tests"]["tests"], states=sum(v.get("states", 0) for v in rows.values()),
                error=max(v.get("error", 0.) for v in rows.values()), flags=[],
                costs={a: [dict(r=r, loose=rows[a+str(i)]["loose"],
                                tight=rows[a+str(i)]["tight"]) for i, r in enumerate(SCALE)]
                       for a in "FP"})


if __name__ == "__main__":
    run("repair-store", PARTS, FILES, evaluate, review)
