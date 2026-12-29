"""Check a known clock with the entire payload present."""
from itertools import product
from pathlib import Path
from math import isfinite
from . import cursor, branch_clock
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-clock"
FILES = [*(D / p for p in ["clock-protocol.md","time-protocol.md","cursor.py","test_clock.py","test_time.py","timing.json","branch_clock.py","rule.py"]),
         f"rip_queue/studies/{NAME}.json", f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]

PARTS = ["tests","broken"]+[f"{t}-{d}-{k}" for t,d,k in product(
    ("early","late"), (1,2,4,8,16), (1,4,16,64))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_time",__package__+".test_clock")
    if part=="broken":
        x = [cursor.run(2,1,e,True,0,1,broken=True) for e in (False,True)]
        return dict(rows=x, flags=[] if max(r["endpoint"] for r in x)<1e-14 else ["link"])
    t,d,k = part.split("-")
    d,s,early = int(d),int(k)/4,t=="early"
    rows,err = {},[]
    for c,g,tag in product((0,1), repeat=3):
        z = cursor.run(d,s,early,tag,c,g)
        ref = branch_clock.trial(d,s,1,"contact" if tag else "clean",c,g,early)
        delta = [abs(z[key]-ref[key]) for key in ("F","full","game")]
        delta.extend([abs(z["answer"]-(c^g)),abs(z["rule"]-1),abs(1-z["endpoint"]),
                      abs(z["L"]-4*d-9),abs(z["duration"]-ref["time"]),z["error"]])
        rows[f"{c}-{g}-{tag}"] = z
        err.extend(delta)
    peak = max(err)
    return dict(data=rows, maximum=peak,
                flags=[] if isfinite(peak) and peak<1e-10 else ["clock"])


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Incomplete Hamiltonian study")
    trials = [rows[p] for p in PARTS[2:]]
    return dict(tests=rows["tests"]["tests"], runs=sum(len(v["data"]) for v in trials),
                maximum=max(v["maximum"] for v in trials),
                size=max(r["dimension"] for v in trials for r in v["data"].values()),
                examples=[rows[k]["data"]["0-1-1"] for k in
                          ("early-1-4","early-16-64","late-1-4")], flags=[])


if __name__=="__main__":
    run(NAME, PARTS, FILES, evaluate, review)
