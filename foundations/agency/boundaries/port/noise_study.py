"""Uniform preparation information, and generation of a second error at the port."""
from pathlib import Path
from . import noise as e
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-return"
FILES = [*(D / p for p in ["protocol.md","test_noise.py","noise.py","wire.py","wire.json"]),
         f"rip_queue/studies/{NAME}.json",f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
SIZES = [*range(4,66,2),96,128,256,512]
PARTS = ["tests",*map(str,SIZES)]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_noise")
    n = int(part)
    p = e.passive(n)
    f = [e.fault(n,end) for end in (n,n+2,2*n)]
    return dict(profile=p,trials=f,flags=p["flags"]+[z["deadline"] for z in f if z["flags"]])


def review(rows):
    if {r["profile"]["n"] for r in rows.values() if "profile" in r}!=set(SIZES):
        raise ValueError("Missing lengths")
    trials = [z for r in rows.values() for z in r.get("trials",[])]
    return dict(tests=rows["tests"]["tests"], lengths=len(SIZES), trials=len(trials),
                samples=sum(z["samples"] for z in trials),
                double_hits=sum(z["double_hit"] for z in trials),
                wrong=sum(z["wrong"] for z in trials),
                flags=[k for k,r in rows.items() if r["flags"]])


if __name__=="__main__":
    run(NAME, PARTS, FILES, evaluate, review)
