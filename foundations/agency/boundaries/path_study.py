"""Check each sample loss and each pair of recording sites separately."""
from pathlib import Path
from . import path
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-path"
FILES = [*(D / p for p in ["protocol.md","path.py","test_path.py"]),
         f"rip_queue/studies/{NAME}.json", f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
PARTS = ["tests",*[f"four-{i}" for i in range(32)],"255","256"]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_path")
    if part.startswith("four-"):
        start = 1+4*int(part.split("-")[1])
        sizes = range(start,start+4)
    else:
        sizes = [int(part)]
    rows = [path.measure(n) for n in sizes]
    return dict(rows=rows,flags=[r["n"] for r in rows if r["flags"]])


def review(rows):
    data = sorted([r for p in PARTS[1:] for r in rows[p]["rows"]],key=lambda r:r["n"])
    if [r["n"] for r in data] != [*range(1,129),255,256]:
        raise ValueError("Incomplete lengths")
    return dict(tests=rows["tests"]["tests"], lengths=len(data),
                sites=sum(r["n"] for r in data), pairs=sum(r["pairs"] for r in data),
                lost=sum(r["replacement"].count(None) for r in data),
                nilpotent=[r["n"] for r in data if r["rank"][-1]==0],
                reverse=[r["n"] for r in data if r["mirror"]],
                repeat=[r["n"] for r in data if r["returned"]],
                flags=[r["n"] for r in data if r["flags"]])


if __name__=="__main__":
    run(NAME, PARTS, FILES, evaluate, review)
