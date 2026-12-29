"""Separate experiments by volunteer, task and reference setting."""
from rip_queue.science import dataset
from .batch import submit,tests
from .trials import GROUPS,flashes,analyze

PARTS = [str(n) for n in range(len(GROUPS))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.photons.test_choice",
                     "foundations.agency.through.photons.test_overlap")
    return flashes(k,dataset("agency-flashes"))


def review(rows):
    data = analyze([rows[k] for k in PARTS])
    flags = [] if data["groups"]==28 and not data["repeated"] else ["coverage"]
    return dict(flags=flags,tests=rows["tests"]["tests"],**data)


if __name__=="__main__":
    submit("lightvision",PARTS,["acquire.py","files.json","choice.py","overlap.py",
           "test_overlap.py","test_choice.py","trials.py","../../../../rip_queue/datasets/agency-flashes.sha256"],
           evaluate,review)
