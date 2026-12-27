"""Certify the zero-coherence boundary and all 45 physical carrier pairs."""
from . import carrier_study as parent, exact as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests
import json
D = parent.D
NAME = "agency-margins"
FILES = [*parent.FILES,parent.__file__,D/"exact.py",D/"test_exact.py",D/"carrier-first.json",D/"boundary.patch",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*(f"p{i}" for i in range(45))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_carrier",__package__+".test_exact")
    return lab.pair(int(part[1:]))


def review(rows):
    # Keep every past perturbation and pointer. Compare the rational
    # moments to the independent pointer sweep without rerunning that sweep.
    old = json.loads((D/"carrier-first.json").read_bytes())
    assert set(old["flags"])=={"tests","review"}
    assert all(not x["flags"] for k,x in old["results"].items() if k!="tests")
    flags = [k for k,x in rows.items() if x["flags"]]
    cells = [rows[f"p{i}"] for i in range(45)]
    error = max(abs(x-y) for j,r in enumerate(cells)
                for x,y in zip(r["scores"],old["results"][f"s{j}"]["W"]))
    if error>1e-10:
        flags.append("exact")
    return dict(flags=flags,tests=rows["tests"]["tests"],worst=error,
                negative=[i for i,x in enumerate(cells) if x["negative"]],
                detected=[i for i,x in enumerate(cells) if x["signal"]],
                rotated=[i for i,x in enumerate(cells) if x["rotated_signal"]])

if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
