"""Apply a single untuned binary gate to all files, separately from humans."""
from rip_queue.science import dataset
from .batch import submit,tests
from .gate import FILES,records,summarize

PARTS = [str(n) for n in range(33)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.photons.test_gate")
    folder = dataset("agency-flashes")
    return dict(flags=[],cells=[records(p,folder) for p in FILES[int(k)::len(PARTS)]])


def review(rows):
    result = summarize([c for k in PARTS for c in rows[k]["cells"]])
    flags = [] if result["files"]==65 and result["relative"]<1e-4 else ["coverage"]
    return dict(flags=flags,tests=rows["tests"]["tests"],**result)


if __name__=="__main__":
    submit("lightgate",PARTS,["acquire.py","files.json","choice.py","overlap.py",
           "follow.md","test_gate.py","trials.py","gate.py",
           "../../../../rip_queue/datasets/agency-flashes.sha256"],evaluate,review)
