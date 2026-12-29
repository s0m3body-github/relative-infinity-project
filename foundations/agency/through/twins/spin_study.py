"""Separated correlations, endpoint realizations and biased-state checks."""
from .batch import submit,tests
from .spin import rotations,scan

PARTS = [str(n) for n in range(50)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.twins.test_spin")
    n = int(k)
    return scan(n) if n<17 else rotations(n-17)


def review(rows):
    a,b = ([rows[k] for k in ks] for ks in (PARTS[:17],PARTS[17:]))
    v = {key:sum(t[key] for t in a) for key in ("records","quantum","local","different","fixed")}
    return dict(flags=[] if v["records"]==17**4 else ["missing"],tests=rows["tests"]["tests"],
                realization_error=max(t["error"] for t in a),biased=sum(t["records"] for t in b),
                bias_error=max(t["error"] for t in b),maximum=max(t["score"] for t in b),**v)


if __name__=="__main__":
    submit("twinspin",PARTS,["spin.py","test_spin.py","forecast.md"],evaluate,review)
