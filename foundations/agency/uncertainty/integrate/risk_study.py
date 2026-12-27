"""Check both decision errors on the three competing pointer tests."""
from . import carrier_study as parent
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from math import exp
import json
D = parent.D
NAME = "agency-risks"
FILES = [*parent.FILES,parent.__file__,D/"test_risk.py",D/"carrier-first.json",D/"sample.patch",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*(f"e{i}" for i in range(21))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_risk",__package__+".test_carrier")
    row = parent.evaluate(part)
    old = json.loads((D/"carrier-first.json").read_bytes())["results"][part]
    assert (row["trial"].get("old")!=old["trial"].get("old"))==(part=="e0")
    previous = old["trial"].pop("old",None)
    current = row["trial"].pop("old",None)
    assert parent.parent.compare(row,old)<1e-10
    risk = {}
    if current:
        risk["old"] = exp(-current*(row["S"]-1)**2/72)
        risk["withdrawn"] = exp(-previous*(row["S"]-1)**2/72)
    effort = row["trial"]
    if "linear" in effort:
        risk["linear"] = exp(-effort["linear"]*(row["linear"]-1)**2/(2*(24/5)**2))
    if "ZX" in effort:
        risk["missing"] = exp(-effort["ZX"]*row["v"]**2/64)
        risk["transverse"] = exp(-effort["XZ"]*row["v"]**2/32)
    return dict(flags=[k for k,y in risk.items() if k!="withdrawn" and y>.01+1e-13],
                risk=risk,effort=effort,corrected=current,withdrawn=previous)


def review(rows):
    flags = [k for k,r in rows.items() if r["flags"]]
    return dict(flags=flags,tests=rows["tests"]["tests"],first=rows["e0"])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
