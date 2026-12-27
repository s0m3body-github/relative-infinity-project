"""Decode both chains and test common phase cancellation against physical mark contacts."""
from . import parent_study as parent, pair as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-companion"
FILES = [*parent.FILES,parent.__file__,D/"pair.py",D/"test_pair.py",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
MODES = ("live","tape","copy","reverse","renewal","echo")
LEVELS = [(15/16,d,s) for d in (1,4,8,10) for s in sorted({0,d//2,d})]
LEVELS += [(f,1,s) for f in (0.,.5) for s in (0,1)]
assert len(LEVELS)==15
PARTS = ["tests",*[f"m{i}" for i in range(len(LEVELS)*len(MODES))]]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_pair")
    i,j = divmod(int(part[1:]),len(LEVELS))
    return lab.trial(*LEVELS[j],MODES[i])


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    cells = [[rows[f"m{i*len(LEVELS)+j}"] for i in range(len(MODES))] for j in range(len(LEVELS))]
    error = max(abs(a[k]-b[k]) for a,b,*_ in cells for k in ("both","one","bare"))
    if error>1e-10:
        flags.append("prewritten")
    return dict(flags=flags,tests=rows["tests"]["tests"],tape=error,
                worst=max(y.get("error",0) for y in rows.values()),
                scores=[[a["f"],a["depth"],a["shared"],a["bare"],a["one"],a["both"],r["both"]]
                        for a,b,x,r,u,h in cells])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
