"""Which disturbance can the observer detect and reverse from public records?"""
from fractions import Fraction as F
from .batch import submit,tests
from .drift import scan,alternator

CASES = [(name,rho) for name in ("stored","coin","channel","rich","A","B")
         for rho in [F(0),F(1,100),F(1,10),F(1,4),F(1,2),F(3,4),F(9,10),F(99,100),F(1)]]
PARTS = [str(n) for n in range(len(CASES))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.feedback.test_drift")
    return scan(*CASES[int(k)])


def review(rows):
    v = {(rows[k]["name"],rows[k]["retention"]):rows[k] for k in PARTS}
    count = sum(x["recovered"] for x in v.values())
    def group(n):
        return [[r,x["target"],x["observed"],x["excess2"],x["perturbation"]]
                for (key,r),x in v.items() if key==n and r in ("0","1/2","9/10","1")]
    return dict(flags=[] if count==35 else ["coverage"],tests=rows["tests"]["tests"],
                recovered=count,abstained=len(v)-count,alternating_nats=str(alternator()),
                stored=group("stored"),channel=group("channel"),gate=group("A"))


if __name__=="__main__":
    submit("loopdrift",PARTS,["target.md","disturbance.md","lamp.py","drift.py",
                              "test_drift.py","../photons/depth.py"],evaluate,review)
