"""Use observed target motion to learn an otherwise hidden correlation law."""
from . import route_study as parent, choice as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-tryfirst"
FILES = [*parent.FILES,parent.__file__,D/"choice.py",D/"test_choice.py",D/"choice-plan.md",D/"choice-plan-push.json",D/"route.json",D/"cost.json",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
LONG = [*range(1,33),64,96,128,256]
CHANGES = [i/20 for i in range(21)]+[.29289,.29290,.70710,.70711]
PARTS = ["tests",*[f"p{i}" for i in range(len(LONG))],*[f"a{i}" for i in range(24)],
         *[f"s{i}" for i in range(len(CHANGES))]]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_choice")
    k = int(part[1:])
    if part[0]=="s":
        return lab.check(8,CHANGES[k])
    return lab.check(LONG[k],0) if part[0]=="p" else lab.check(k+1,1)


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    persistent = [rows[f"p{i}"] for i in range(len(LONG))]
    alternate = [rows[f"a{i}"] for i in range(24)]
    return dict(flags=flags,tests=rows["tests"]["tests"],
                first=[next((x for x in group if x["first"]),None) for group in (persistent,alternate)],
                persistent=persistent[-1],alternate=alternate[-1],
                worst=max(y.get("error",0) for y in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
