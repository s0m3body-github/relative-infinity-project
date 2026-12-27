"""Readers for both ends of a flight and local correlations of the return."""
from math import pi
from . import history_study as parent, readout as r
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-parityread"
FILES = [*parent.FILES,parent.__file__,*(D/y for y in ("history.json","pair-plan.md",
        "pair-plan-push.json","readout.py","test_readout.py")),
        f"rip_queue/studies/{NAME}.json",
        *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = [*parent.PARTS,*(f"t{i}" for i in range(-10,11))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_readout")
    if part.startswith("t"):
        return r.last(int(part[1:])*pi/16)
    return r.trial(part[0],int(part[1:]))


def review(rows):
    return dict(flags=[k for k,y in rows.items() if y["flags"]],tests=rows["tests"]["tests"],
                worst=max(y.get("error",0) for y in rows.values()),
                negative=sum(y.get("controls",0) for y in rows.values()),
                cases={k:rows[k] for k in ("X15","Y15","Z15","P15","t8")})


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
