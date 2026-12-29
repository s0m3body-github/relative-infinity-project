"""Compare stable coarse information with exact recovery on the finite test grid."""
from fractions import Fraction as F
from .batch import submit,tests
from .bounds import price

PARTS = [str(n) for n in range(33)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.feedback.test_bounds")
    i = int(k)
    return price(F(i,16) if i<=16 else F(1,2**(i-12)))


def review(rows):
    v = [rows[k] for k in PARTS]
    return dict(flags=[] if len({r["retention"] for r in v})==len(v) else ["duplicates"],
                tests=rows["tests"]["tests"],examples=[v[i] for i in (0,1,4,8,16,19,32)])


if __name__=="__main__":
    submit("loopbounds",PARTS,["bounds.py","test_bounds.py","drift.py","lamp.py",
                               "disturbance.md","../photons/depth.py"],evaluate,review)
