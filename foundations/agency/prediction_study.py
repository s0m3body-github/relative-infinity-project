"""Compare every six-question word at fixed port budgets and clocks."""
from pathlib import Path
import numpy as np
from . import prediction as p
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-forecast"
FILES = [*(D / p for p in ["forecast.md","prediction.py","test_prediction.py"]),
         f"rip_queue/studies/{NAME}.json", f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]

PARTS = ["tests"]+[f"mask-{i}" for i in range(64)]


def compare(mask):
    words = np.arange(64,dtype=np.uint8)
    u,g,w = words[None,None,:], words[None,:,None], words[:,None,None]
    k = (mask & 31).bit_count()
    expected = 64 >> k
    goals = u ^ g
    pop = np.array([i.bit_count() for i in range(64)])
    intact = p.machine(u,g,w,mask,"cell")["action"]
    miss = pop[goals ^ intact][0]
    costs = [int(miss[[0,63]].sum()), int(miss[[21,42]].sum()), int(miss.sum())]
    flags = []
    if costs[2]!=64*64*3 or (mask==63 and costs[:2]!=[64,704]):
        flags.append("objective")
    counts = {}
    for cut in ("live","out","back"):
        for flip in ("none","logical","original"):
            a = p.machine(u,g,w,mask,"cell",cut,flip)
            b = p.machine(u,g,w,mask,"chain",cut,flip)
            if flip=="original":
                if not np.all((a["action"] ^ b["action"]) & 4):
                    flags.append(f"indistinguishable material cells {cut}")
            elif any(not np.array_equal(a[t],b[t]) for t in ("action","errors","port")):
                flags.append(f"lost equivalence {cut} {flip}")
            if flip=="none":
                frozen = p.machine(u,g,w,mask,"frozen",cut)
                if not np.all(frozen["action"]==u):
                    flags.append("frozen")
                if not np.all(np.sort(a["action"],axis=2)==words):
                    flags.append("pooled")
                # For fixed u,g the intact word is certain. Its mass under
                # independent donor replay gives conditional TV by subtraction.
                matched = (a["action"]==intact).sum(axis=0)
                counts[cut] = [int(matched.min()),int(matched.max())]
                if not np.all(matched==(64 if cut=="live" else expected)):
                    flags.append("conditional")
    return dict(coverage=64**3, mask=mask, usable=k, matches=counts,
                errors=costs, flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_prediction")
    return compare(int(part.split("-")[1]))


def review(rows):
    if set(rows)!=set(PARTS) or {v.get("mask") for v in rows.values()} != {None,*range(64)}:
        raise ValueError("Coverage")
    return dict(tests=rows["tests"]["tests"], contexts=sum(r.get("coverage",0) for r in rows.values()),
                full=rows["mask-63"], none=rows["mask-0"],
                failed=[k for k,r in rows.items() if r["flags"]], flags=[])


if __name__=="__main__":
    run(NAME, PARTS, FILES, evaluate, review)
