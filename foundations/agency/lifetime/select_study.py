"""Selection bias and decisions under the same deadline."""
from .batch import submit,tests
from .selection import compare,readout

POINTS = [(q,h) for q in (8,10,12,13,14,15,16) for h in (7,8)]
POINTS.extend((14,h) for h in range(1,7))
PARTS = ["history"]+[f"s{i}" for i in range(len(POINTS))]


def evaluate(k):
    if k=="tests":
        return tests(*[__package__+".test_"+s for s in
                       ("birth","mark","boundary","return","gate","selection")])
    if k=="history":
        return readout()
    return compare(*POINTS[int(k[1:])])


def review(rows):
    x = rows["history"]
    return dict(tests=rows["tests"]["tests"],flags=[k for k in PARTS if rows[k]["flags"]],
                challenge=rows["s9"]["percent"],disagree=x["venture"]["disagree"],
                held=x["joint"],missing=x["misses"])


if __name__=="__main__":
    submit("sieve",PARTS,["boundary-plan.md","selection-plan.md","cell.py","planner.py",
           "mark.py","forward.py","boundary.py","selection.py","birth.json","venture.json",
           "unknown.json","test_mark.py","test_boundary.py","test_birth.py","test_gate.py",
           "test_return.py","test_selection.py"],evaluate,review)
