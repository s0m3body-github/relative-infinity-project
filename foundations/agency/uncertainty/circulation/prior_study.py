"""Fresh controls on the parent and extended tests of its separated decision."""
from importlib import import_module
from pathlib import Path
import json
from ..integrate import optimal, replay_study
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-counterchecks"
OLD = {
    "meter": "meter",
    "decision": "decision",
    "optimal": "optimal",
    "feedback_retry": "feedback",
    "motion": "motion",
    "risk": "risk",
    "receiver": "receiver",
    "exact": "exact"
}
MODULES = {k:import_module("..integrate."+k+"_study",__package__) for k in OLD}
FILES = [D/"__init__.py", D/"protocol.md", D/"plan-push.json",
         *(path for k,m in MODULES.items() for path in (*m.FILES,m.__file__,m.D/(OLD[k]+".json"))),
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests", *[k+"-"+str(j) for k,m in MODULES.items() for j in range(0,len(m.PARTS),4)],
         *(f"n{i}" for i in range(17,33))]


def evaluate(part):
    if part=="tests":
        return tests("foundations.agency.uncertainty.integrate.test_decision",
                     "foundations.agency.uncertainty.integrate.test_optimal")
    if part.startswith("n"):
        return optimal.proof(int(part[1:]))
    k,index = part.split("-")
    m = MODULES[k]
    saved = json.loads((m.D/(OLD[k]+".json")).read_bytes())["results"]
    errors = {}
    for key in m.PARTS[int(index):int(index)+4]:
        trial = json.loads(json.dumps(m.evaluate(key)))
        assert not trial["flags"]
        prior = saved[key]
        if k=="optimal" and key!="tests":
            # LP weights need not be unique. Check the exact signs in
            # optimal.proof, then compare the classifier and the score.
            for row in (prior,trial):
                for tag in ("slack","weight"):
                    row.pop(tag,None)
        errors[key] = replay_study.compare(trial,prior)
    return dict(flags=[k for k,v in errors.items() if v>1e-9],errors=errors)


def review(rows):
    return dict(flags=[k for k,v in rows.items() if v["flags"]],
                sizes={k:len(m.PARTS) for k,m in MODULES.items()},
                worst=max(v for y in rows.values() for v in y.get("errors",{}).values()),
                certified=[i for i in range(17,33) if rows[f"n{i}"].get("exact")])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
