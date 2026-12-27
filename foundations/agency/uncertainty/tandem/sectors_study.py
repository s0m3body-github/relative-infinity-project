"""Enumerate support covers and certify complete classical plus quantum memory costs."""
from . import cost_study as parent, sectors as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-sectors"
FILES = [*parent.FILES,parent.__file__,D/"sectors.py",D/"test_sectors.py",D/"sectors-plan.md",D/"sectors-plan-push.json",D/"cost.json",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests","cover",*[f"b{i}" for i in range(5)],*[f"d{i}" for i in range(16)],
         *[f"x{i}" for i in range(17)]]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_sectors")
    if part=="cover":
        return lab.covers()
    i = int(part[1:])
    if part[0]=="b":
        return lab.boundary(i)
    if part[0]=="d":
        return lab.assess(lab.F(15,16)**i)
    return dict(flags=[],grid=[lab.assess(lab.F(j,256)) for j in range(i,257,17)])


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    bounds = [rows[f"b{i}"] for i in range(5)]
    return dict(flags=flags,tests=rows["tests"]["tests"],cover=rows["cover"],
                grid=sum(len(r.get("grid",[])) for r in rows.values()),
                bounds=[[r["display"],r["left"]["totals"],r["right"]["totals"]] for r in bounds],
                costs=[rows[f"d{i}"]["totals"] for i in range(16)])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
