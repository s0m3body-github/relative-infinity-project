"""Can ordinary tests see a fault that propagates through two different paths?"""
from fractions import Fraction as F
from .batch import submit,tests
from .audit import compare,prices

V = tuple(F(x,10) for x in (0,1,2,3,4,5,6,7,9))
K = tuple(F(x,10) for x in (-10,-7,-4,0,2,4,7,9,10))
PARTS = [str(n) for n in range(len(V)*len(K))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.keeper.test_audit")
    i,j = divmod(int(k),len(K))
    row = compare(V[i],K[j])
    if V[i]==K[j] and V[i] in (F(2,5),F(7,10),F(9,10)):
        lo,_,mid,_,hi = map(F,row["accuracy"])
        row["tests"] = [prices(lo,hi),prices(mid,hi)]
        if lo==F(2,5):
            row["tests"].append(prices(lo,mid))
    return row


def review(rows):
    a = [rows[k] for k in PARTS]
    sample = [r for r in a if "tests" in r]
    return dict(flags=[] if len(sample)==3 else ["missing"],tests=rows["tests"]["tests"],
                cases=len(a),paths=sum(r["paths"] for r in a),examples=sample)


if __name__=="__main__":
    submit("audit",PARTS,["audit.md","audit.py","test_audit.py","wire.py","bit.py",
                          "../twins/route.py","../twins/spin.py","../feedback/echo.py",
                          "../photons/pixels.py"],evaluate,review)
