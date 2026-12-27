"""Compare simultaneous evidence and physical returns at equal budgets."""
from . import route_study as parent, learn as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-foresight"
FILES = [*parent.FILES,parent.__file__,D/"learn.py",D/"test_learn.py",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*[f"n{i}" for i in (*range(1,17),20)]]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_learn")
    return lab.study(int(part[1:]))


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    cells = [rows[f"n{i}"] for i in (1,2,4,8,16,20)]
    return dict(flags=flags,tests=rows["tests"]["tests"],first=cells[0],
                worst=max(y.get("error",0) for y in rows.values()),
                scores=[[a[k] for k in ("games","wins","delayed","side","joint","both_early")] for a in cells])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
