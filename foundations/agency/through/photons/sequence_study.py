"""Sensitivity to assignment history and a deterministic list control."""
from rip_queue.science import dataset
from .batch import submit,tests
from .sequence import assemble,analyze,GROUPS

PARTS = [str(n) for n in range(len(GROUPS))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.photons.test_sequence")
    return assemble(k,dataset("agency-flashes"))


def review(rows):
    result = analyze([rows[k] for k in PARTS])
    flags = [] if result["trials"]==22106 else ["coverage"]
    for x in result["groups"].values():
        if x["models"]["1"]["weight"] or any(z["unrestricted"]!=[0.,0.] for z in x["models"].values()):
            flags.append("stored")
    return dict(flags=flags,tests=rows["tests"]["tests"],**result)


if __name__=="__main__":
    submit("lightsequence",PARTS,["acquire.py","files.json","choice.py","overlap.py",
           "schedule.md","test_sequence.py","trials.py","sequence.py",
           "../../../../rip_queue/datasets/agency-flashes.sha256"],evaluate,review)
