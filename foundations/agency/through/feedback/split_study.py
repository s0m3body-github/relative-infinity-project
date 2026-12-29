"""Review every split of the first observation budget."""
from fractions import Fraction
from .batch import submit,tests
from .split import check

SPLITS = [(r,ell) for r in range(2,11) for ell in range(r+1)]
PARTS = [str(i) for i in range(len(SPLITS))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.feedback.test_split")
    return check(*SPLITS[int(k)])


def review(rows):
    v = [rows[k] for k in PARTS]
    def report(x):
        return [x["addresses"],x["readings"],float(Fraction(x["fair"]["tv"])),
                float(Fraction(x["tuned"]["tv"]))]
    return dict(flags=[] if [(x["r"],x["addresses"]) for x in v]==SPLITS else ["missing"],
                tests=rows["tests"]["tests"],splits=len(v),stored_per_gate=sum(x["states"] for x in v),
                small=[report(x) for x in v if x["r"]==2],
                large=[report(x) for x in v if x["r"]==10])


if __name__=="__main__":
    submit("loopsplit",PARTS,["split.py","test_split.py","../photons/depth.py"],evaluate,review)
