"""Check both timing arms and challenge the archived cut using a scalar recurrence."""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

from .batch import plain, submit, tests
from .reset import B, HALF, readings, cut
from .lag import pair, compare, excess, distance
from ..reliance.channel import EVENT, CORRECT

MODES = ("full","hit","life")
U = (F(0),F(1,2),F(3,4),F(7,8),F(19,20),F(99,100),F(199,200),
     F(997,1000),F(499,500),F(999,1000),F(1))
PARTS = [s+str(h) for h in range(1,33) for s in "je"]+[
    f"t{i}" for i in range(len(MODES)*len(U))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.calibration.test_lag")
    flags = []
    if k[0]!="t":
        row = json.loads(Path(__file__).with_name("signmix.json").read_text())["results"][k]
        h,keep = row["h"],row["keep"]
        fair = excess(h,HALF,keep)
        if fair!=F(row["fair"])-B**h or excess(h,F(1),keep)!=F(row["static"])-B**h:
            flags.append("levels")
        if row["cut"]:
            p = F(row["cut"])
            if excess(h,p,keep)!=0 or not excess(h,(p+1)/2,keep)>0:
                flags.append("boundary")
        return plain(dict(flags=flags,fair=fair,cut=row["cut"]))
    i,j = divmod(int(k[1:]),len(U))
    mode,u = MODES[i],U[j]
    z = compare(mode,u)
    spent = 0
    signal = sum(abs(x-y) for _,(x,y,_) in readings(mode))/(2*F(1792))
    tv = (u**2-u**4)*signal**2/4
    for first in (0,1):
        for rules in product((0,1),repeat=len(readings(mode))):
            spent += 1
            base = pair(mode,u,1,True,first,rules)
            lagged = pair(mode,u,2,False,first,rules)
            if base!=pair(mode,u,1,False,first,rules) or base!=pair(mode,u,2,True,first,rules):
                flags.append("indistinguishability")
            if distance(base,lagged)!=tv or sum(sum(w) for w in lagged.values())!=1:
                flags.append("distance")
            if (base!=pair(mode,u,1,True,first,rules,True)
                or lagged!=pair(mode,u,2,False,first,rules,True)):
                flags.append("tickets")
    if mode!="life":
        x = cut(18)
        threshold = x/(1-x)-1
        for key,power in (("memory",2),("drift",4)):
            p = (1+u**power)/(2+u**power)
            if (z[key]>B**21)!=(u**power>threshold):
                flags.append("decision")
            mass = F(49,256)**2*(2+u**power)/2
            if z[key]-B**21!=B**3*mass*excess(18,p):
                flags.append("direct")
    if z["mismatched"]>z["drift"] or z["other"]>z["memory"]:
        flags.append("regret")
    return plain(dict(flags=flags,u=u,mode=mode,programs=spent,**z,
                      impact=[float(z[key]-B**21) for key in ("memory","drift","mismatched")],
                      birth_gain=float((z["memory"]-B**21)*EVENT*CORRECT)))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=len(PARTS),
                programs=sum(rows[k]["programs"] for k in PARTS if k.startswith("t")),
                different=[k for k in PARTS if k.startswith("t")
                           and F(rows[k]["memory"])>B**21==F(rows[k]["drift"])],
                example=rows["t8"])


if __name__=="__main__":
    submit("lagproof",PARTS,["signmix.json","lag-plan.md","reset-plan.md","reset.py","lag.py",
                             "test_lag.py"],evaluate,review)
