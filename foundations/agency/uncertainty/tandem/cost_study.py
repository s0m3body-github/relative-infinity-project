"""Test the terminal exception and the minimum entanglement dimension across one split."""
from . import bridge_study as parent, cost as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-railcost"
FILES = [*parent.FILES,parent.__file__,D/"cost.py",D/"test_cost.py",D/"cost-plan.md",D/"cost-plan-push.json",D/"bridge.json",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
CUTS = [(n,k) for n in range(2,6) for k in range(1,n)]
DEPTHS = [*range(20),100]
PARTS = ["tests",*[f"s{i}" for i in range(40)],*[f"d{i}" for i in DEPTHS],*[f"e{i}" for i in range(4)]]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_cost")
    i = int(part[1:])
    if part[0]=="s":
        return lab.split(*CUTS[i%10],(0.,.5,15/16,1.)[i//10])
    return lab.depth(i) if part[0]=="d" else lab.endpoint(i)


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    return dict(flags=flags,tests=rows["tests"]["tests"],
                ranks=[rows[f"s{i}"]["rank"] for i in range(10)],
                sizes=[rows[f"d{i}"]["number"] for i in DEPTHS],
                worst=max(y.get("error",0) for y in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
