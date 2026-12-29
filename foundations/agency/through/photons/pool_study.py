"""File-weighted eligibility, matched controls and a command leak."""
from rip_queue.science import dataset
from .batch import submit,tests
from .pool import blocks,summarize,GROUPS

PARTS = [str(n) for n in range(len(GROUPS))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.photons.test_pool")
    return blocks(k,dataset("agency-flashes"))


def review(rows):
    results = summarize([rows[k] for k in PARTS])
    obs = results["groups"]
    n = sum(obs[k]["trials"] for k in ("equal","Detection","Discrimination"))
    flags = [] if n==22106 and results["files"]==176 and results["invalid"]==1 else ["input"]
    return dict(flags=flags,tests=rows["tests"]["tests"],**results)


if __name__=="__main__":
    submit("lightpool",PARTS,["acquire.py","files.json","choice.py","overlap.py",
           "challenge.md","test_pool.py","trials.py","pool.py",
           "../../../../rip_queue/datasets/agency-flashes.sha256"],evaluate,review)
