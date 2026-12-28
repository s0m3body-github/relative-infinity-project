"""Prior thresholds, selected survivors, and the price of being calibrated incorrectly."""
from fractions import Fraction as F

from .policy import Plan, DEN, mix, threshold
from .forward import operate
from .batch import plain, submit, tests
from ..reliance.channel import EVENT, CORRECT
from ..reliance.fair import static

PARTS = [a+str(h) for h in range(1,33) for a in "je"]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.calibration.test_mix")
    h,keep = int(k[1:]),k[0]=="j"
    flags = []
    p = F(1,2)
    cut,line,steps = threshold(h,keep)
    passive = F(7,8)**h
    plan = Plan(keep)
    table = plan.compile(h,p)
    z = operate(table,keep)
    score = mix(z["score"],p)
    frozen = operate(plan.compile(h,F(1)),keep)["score"]
    baseline = static(h,keep)
    seen = (baseline+passive)/2
    constant = max(((F(119,128)**i+F(21,128)**i)/4+F(35,64)**i/2)*F(7,8)**(h-i)
                   for i in range(h+1))
    if z!=operate(table,keep,preset=True) or z["score"]!=plan.vector(h,p):
        flags.append("physical")
    if operate(table,keep,flip=True)["score"]!=tuple(z["score"][i] for i in (1,0,2)):
        flags.append("swapped")
    if mix(frozen,F(1))!=baseline or not max(constant,mix(frozen,p))<=score<=seen:
        flags.append("reference")
    if plan.score(h,F(0))!=passive or (cut is None)!=(h<12):
        flags.append("no safe improvement")
    if cut is not None and (mix(line,cut)!=passive*DEN**h or (p>cut)!=(score>passive)):
        flags.append("cut")
    if score>passive and z["score"][2]>=passive:
        flags.append("risk")
    return plain(dict(flags=flags,h=h,keep=keep,cut=cut,witness=line,steps=steps,
                      passive=passive,fair=score,birth=score*EVENT*CORRECT,constant=constant,
                      calibrated=seen,static=baseline,frozen=frozen,execution=z,
                      width=max(map(len,table)),first=table[0],table=table if h in (18,24) else None))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {}
    for h in range(1,33):
        a,b = (rows[s+str(h)] for s in "je")
        if F(a["fair"])<F(b["fair"]):
            flags.append(["erased",h])
        if h>=12:
            c,e = F(a["cut"]),F(b["cut"])
            if c>e or (h>12 and c>F(rows[f"j{h-1}"]["cut"])):
                flags.append(["ordering",h])
            report[h] = dict(cut=float(c),erased_cut=float(e),prior_gap=float(e-c),
                             fair_gain=float(F(a["fair"])-F(a["passive"])),
                             regret=float(F(a["calibrated"])-F(a["fair"])))
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=len(PARTS),report=report)


if __name__=="__main__":
    submit("signmix",PARTS,["test_mix.py","../reliance/fair.py","../reliance/plans.py"],
           evaluate,review)
