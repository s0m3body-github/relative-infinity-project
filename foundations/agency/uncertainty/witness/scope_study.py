"""Contrast on the complete record and a two-register receiver."""
from math import pi
from . import readout_study as parent, scope as s
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-weakread"
FILES = [*parent.FILES,parent.__file__,*(D/y for y in ("scope-plan.md","scope-plan-push.json",
        "scope.py","test_scope.py")),
        f"rip_queue/studies/{NAME}.json",
        *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
ANGLES = (0.,.001,.01,.03,.05,.1,.2,.3,.5,pi/4,pi/2,-.2)
PARTS = ["tests",*(f"{tag}-{j}" for tag in ("uniform","pair","small") for j in range(len(ANGLES))),
         *(f"laps-{j}" for j in range(1,12))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_scope")
    tag,k = part.split("-")
    if tag=="laps":
        return s.assess("uniform",.2,int(k))
    angle = ANGLES[int(k)]
    if tag=="small":
        return s.small(angle)
    return s.assess(tag,angle,12)


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    report = []
    for i,t in enumerate(ANGLES):
        r = rows[f"uniform-{i}"]
        report.append([t,r["bell"],r["initial"][0],r["final"][0],r["late"][0]])
    curve = [rows[f"laps-{j}"]["initial"][0] for j in range(1,12)]+[report[6][2]]
    if any(b<a-1e-6 for a,b in zip(curve,curve[1:])):
        flags.append("retention")
    return dict(flags=flags,tests=rows["tests"]["tests"],uniform=report,retained=curve,
                worst=max(y.get("error",0.) for y in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
