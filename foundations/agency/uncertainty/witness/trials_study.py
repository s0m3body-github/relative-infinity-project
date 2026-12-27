"""Collect the finite-sample and common-past controls without simulated frequencies."""
from fractions import Fraction as F
from . import trials as t, baseline_study as parent
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-samplecost"
FILES = [*parent.FILES,parent.__file__,t.source.D/"reference.json",
         *(D/y for y in ("scope-plan.md","scope-plan-push.json","trials.py","test_trials.py")),
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests","predictable",*(f"{mode}-{rate}" for mode in ("any","sum","feedback")
                                for rate in (1,2,4,8,16,64))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_trials")
    if part=="predictable":
        return dict(flags=[],hidden=t.announced(False),announced=t.announced(True),
                    same_copy=t.device(True))
    mode,rate = part.split("-")
    prob = F(1,int(rate))
    if mode=="feedback":
        return dict(flags=[],**t.adaptive(24,prob))
    return dict(flags=[],**{str(k):t.budget(mode,k,prob) for k in (10,20,100,1000)})


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    return dict(flags=flags,tests=rows["tests"]["tests"],switch=rows["predictable"],
                counts={k:r["20"]["trials"] for k,r in rows.items() if "20" in r})


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
