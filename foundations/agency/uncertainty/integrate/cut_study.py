"""Bound coherent access over all flights across an odd cut and activate a shared error."""
from . import decision_study as parent, cut as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-collective"
FILES = [*parent.FILES,parent.__file__,D/"cut.py",D/"test_cut.py",D/"decision.json",D/"cut-plan.md",D/"cut-plan-push.json",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*(f"{tag}{i+1}" for tag,n in (("x",4),("n",16),("r",8)) for i in range(n))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_cut")
    return {"x":lab.verify,"n":lab.bound,"r":lab.common}[part[0]](int(part[1:]))


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    if not rows["n4"]["strictly_below"] or rows["x4"]["least"]!=-.5:
        flags.append("fourth")
    return dict(flags=flags,tests=rows["tests"]["tests"],
                bounds=[[r["n"],r["loss"],r["headroom"]] for r in
                        (rows[f"n{i}"] for i in range(1,17))],common=rows["r4"])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
