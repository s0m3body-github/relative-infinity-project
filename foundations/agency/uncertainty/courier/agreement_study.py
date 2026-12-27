"""Compare collective state access, product readouts and physical delivery."""
from . import agreement as g, joint_study as parent
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = g.D
NAME = "agency-agreement"
FILES = [*parent.FILES,parent.__file__,*(D/y for y in ("joint.json","ballistic-plan.md",
        "ballistic-plan-push.json","agreement.py","test_agreement.py")),
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*(f"{a}-{b}" for a in "XYZ" for b in ("first","compatible"))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_agreement")
    axis,tag = part.split("-")
    team = g.load(axis,tag)
    states = g.physical(team,axis)
    info = g.summary(states)
    minimum = [s for s,v in info.items() if v["bases"] and not any(
               set(t)<set(s) and w["bases"] for t,w in info.items())]
    error = max(max(v["residual"],abs(v["best"]-v["distance"])) for v in info.values())
    reply = {}
    if part=="X-first":
        for key,expected in (("arrived",1.),("unsent",.5),("wrong",.5),("erase",.5),("flip",0.)):
            reply[key] = g.deliver(states,key!="unsent",**({key:True} if key in
                                              ("wrong","erase","flip") else {}))
            error = max(error,abs(reply[key]-expected))
        reply["arrival"] = str(g.flight())
        if "ZX" not in info["23"]["bases"] or any(len(s)==1 for s in minimum):
            error = 1.
    if tag=="compatible" and set(minimum)!=set("0123"):
        error = 1.
    return dict(flags=[] if error<1e-10 else ["access"],minimum=minimum,info=info,
                delivery=reply,error=error)


def review(rows):
    runs = {k:v for k,v in rows.items() if k!="tests"}
    return dict(flags=[k for k,y in rows.items() if y["flags"]],tests=rows["tests"]["tests"],
                min_sets={k:y["minimum"] for k,y in runs.items()},
                worst=max(y["error"] for y in runs.values()),delivery=runs["X-first"]["delivery"])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
