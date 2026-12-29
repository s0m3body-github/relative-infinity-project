"""Post hoc sensitivity around the observed loss. Avoid assuming monotonicity."""
from fractions import Fraction as F
from .batch import plain,submit,tests
from .reserve import dispatch
from .uniform import compare

PARTS = ["P"+str(i) for i in range(1,41)]+["D"+str(i) for i in range(1,9)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.uncalibrated.test_uniform")
    gate = k[0]=="P"
    d = 2 if gate else int(k[1])
    eta = F(int(k[1:]),4000000) if gate else F(0)
    out = {}
    for z in ([(8,8)] if gate else [(e,m) for e in (2,4,6,8) for m in range(1,9)]):
        row = compare(dispatch(z,d,gate),d,eta,gate)
        points = row.pop("at")
        if gate:
            row["net96"] = format(float(points[96]),".11g")
        out[str(z[0])+str(z[1])] = row
    return plain(dict(flags=[],eta=eta,data=out))


def review(rows):
    pts = {i:rows["P"+str(i)]["data"]["88"] for i in range(1,41)}
    cert = {term:[i for i,row in pts.items() if row["conclusion"]==term]
            for term in ("gain","loss","unresolved")}
    other = {p+key:r for p in PARTS if p[0]=="D" for key,r in rows[p]["data"].items()}
    return plain(dict(flags=[],tests=rows["tests"]["tests"],perFourMillion=cert,
                      first={i:v["first"] for i,v in pts.items() if v["wins"]},
                      transitions=sum(len(row["changes"])>1 for row in pts.values()),
                      outside=[k for k,v in other.items() if v["conclusion"]!="loss" or v["wins"]]))


if __name__=="__main__":
    submit("lawuniform",PARTS,["uniform.py","test_uniform.py","tail.py","trace.py","body.py","reserve.py",
                              "reserve-plan.md","price-plan.md","lawtail.json"],evaluate,review)
