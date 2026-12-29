"""Keep point, sensitivity, and null distinct. No simulated clinical trials."""
from fractions import Fraction as F
import json
from math import log2
from .batch import ROOT, submit, tests
from .optics import certificates, measure

PARTS = ["minus2","minus1","point","plus1","plus2","chance"]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.test_optics")
    item = json.loads((ROOT/"optics.json").read_text())
    p = F(item["estimate"])+(PARTS.index(k)-2)*F(item["reported_sem"])
    if k=="chance":
        p = F(1,2)
    lo,hi = certificates(p)
    results = [measure(w) for w in (lo,hi)]
    flags = [] if results==[(p,p,abs(2*p-1)),(p,p,1)] else ["identification"]
    return dict(flags=flags, models=[list(map(str,w)) for w in (lo,hi)],
                accuracy=str(p), use_bounds=[str(r[-1]) for r in results],
                symmetric_information=1+sum(float(z)*log2(z) for z in (p,1-p)))


def review(rows):
    return dict(flags=[], tests=rows["tests"]["tests"], point=rows["point"],
                sensitivity={k:rows[k]["use_bounds"] for k in PARTS})


if __name__=="__main__":
    submit("throughoptics",PARTS,["optics.json","optics.py","test_optics.py"],evaluate,review)
