"""Compare two-bit instruction memory to a receiver with no interflight quantum gates."""
from . import pair_study as parent, bridge as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-shortlink"
FILES = [*parent.FILES,parent.__file__,D/"bridge.py",D/"test_bridge.py",D/"bridge-plan.md",D/"bridge-plan-push.json",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
VIS = (0.,.01,.05,.1,.25,.5,.75,1.,-.25,-.5,-1.,(15/16)**10)
PARTS = ["tests",*[f"s{i}" for i in range(1,5)],*[f"g{i}" for i in range(96)]]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_bridge")
    if part.startswith("s"):
        return lab.same(int(part[1:]))
    i,j = divmod(int(part[1:]),8)
    f = VIS[i]
    c = (1.,(1+f*f)/2,f*f,2*abs(f)-1)[j//2]
    return lab.play(f,c,c,f) if j%2==0 else lab.play(f,c,1.,.5)


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    cells = [rows[f"g{i*8}"] for i in range(len(VIS))]
    return dict(flags=flags,tests=rows["tests"]["tests"],relay=[rows[f"s{i}"] for i in range(1,5)],
                worst=max(y.get("error",0) for y in rows.values()),
                scores=[[a["visibility"],a["old"],a["score"],a["trials"]] for a in cells])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
