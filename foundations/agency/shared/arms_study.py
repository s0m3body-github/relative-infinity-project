"""Challenge whole-program and causal-support identification separately."""
from collections import Counter
from .batch import submit,tests
from .arms import classify, majority, signature, support

PARTS = [str(i) for i in range(32)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.shared.test_arms")
    return dict(flags=[], classes=[classify(i) for i in range(int(k),256,32)])


def review(rows):
    classes = [c for k in PARTS for c in rows[k]["classes"]]
    groups = len({c["single"] for c in classes})
    n = sum(c["programs"] for c in classes)
    m = sum(c["monotone"] for c in classes)
    observed = [1,groups,n]
    restricted = [1,sum(bool(c["monotone"]) for c in classes),m]
    histograms = {name:{str(i):v for i,v in sorted(Counter(len(c[name]) for c in classes
                  if c[name]).items())} for name in ("supports","increasing")}
    table = [majority(4,j) for j in range(4)]
    distinguish = [len({signature(f,k) for f in table}) for k in range(3)]
    flags = []
    if observed!=[1,256,16384] or m!=166 or distinguish!=[1,1,4]:
        flags.append("receiver or question count")
    return dict(flags=flags, tests=rows["tests"]["tests"], by_radius=observed,
                monotone=restricted, supports_per_single_class=histograms,
                majority=distinguish, live=[support(f) for f in table])


if __name__=="__main__":
    submit("jointarms",PARTS,["arms.py","test_arms.py","probe-plan.md"],evaluate,review)
