"""Physical versus abstract phase checks. No access to a noise label."""
from math import pi, sin, sqrt
from . import baseline_study as parent, local as l
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-addresses"
FILES = [*parent.FILES,parent.__file__,D/"local.py",D/"test_local.py",
        f"rip_queue/studies/{NAME}.json",
        *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
ANGLES = (0.,.0001,.001,.01,.05,.1,.2,.3,.5,pi/8,pi/4,pi/2,-.2,-pi/4,pi)
PARTS = ["tests",*(f"u{i}" for i in range(len(ANGLES))),
         *(f"p{i}{j}" for i in range(1,8) for j in range(1,8) if i!=j)]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_local")
    if part[0]=="u":
        t = ANGLES[int(part[1:])]
        trial = l.analyse([t]*7)
        target = 3*sqrt(7)/8*sin(2*t)**2
        ref = l.b.coherent(t)
        err = max(trial["error"],abs(trial["distance"]-target),abs(trial["uniform"]-target),
                  *(abs(v-w) for v,w in zip(ref["ell"],trial["ell"])))
        trial["error"] = float(err)
        return dict(flags=[] if err<1e-10 else ["uniform"],t=t,**trial)
    i,j = map(int,part[1:])
    trials = [l.two(i,j,t) for t in (0.,.2,pi/4,pi/2,pi,-pi/2)]
    return dict(flags=[k for k,y in enumerate(trials) if y["flags"]],
                error=max(y["error"] for y in trials),right=trials[3],flipped=trials[5],
                signed=[y["signed"] for y in trials])


def review(rows):
    return dict(flags=[k for k,y in rows.items() if y["flags"]],tests=rows["tests"]["tests"],
               worst=max(y.get("error",0) for y in rows.values()),
               equal=[[t,rows[f"u{k}"]["distance"]] for k,t in enumerate(ANGLES)],
               ideal=rows["p12"]["right"])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
