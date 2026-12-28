"""Fixed versus early calibration. One price is lost time, the other is expended loads."""
from fractions import Fraction as F

from .batch import plain, submit, tests
from .stop import Experiment
from .reset import B
from ..reliance.channel import EVENT, CORRECT

MODES = {"f":"full","j":"hit","l":"life"}
PARTS = [s+str(h) for h in range(17,25) for s in MODES]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.calibration.test_stop")
    h = int(k[1:])
    lab = Experiment(h,MODES[k[0]])
    fixed = [lab.optimize(n,False) for n in range(7)]
    gains = [lab.optimize(n,True) for n in range(7)]
    positive = lab.optimize(6,True,False)
    run = lab.operate(6,True)
    flags = []
    if not (run["value"]==gains[-1]>=max(fixed)>=B**h and gains[-1]>=positive):
        flags.append("order")
    if run["replay"]>fixed[0] or run!=lab.operate(6,True,True):
        flags.append("replay")
    if any(v<max(fixed[:i+1]) or (i and v<gains[i-1]) for i,v in enumerate(gains)):
        flags.append("stock")
    if run["loads"]!=lab.solve(h,6,(1,1,2),True,True)[1]:
        flags.append("bill")
    if (gains[-1]>B**h)!=(h>=18):
        flags.append("earliest")
    return plain(dict(flags=flags,h=h,mode=lab.mode,fixed=fixed,early=gains,positive=positive,
                      execution=run,passive=B**h,enrolment=1-fixed[0]/gains[-1],
                      birth=EVENT*CORRECT*gains[-1]))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {}
    for h in range(17,25):
        f,j,l = (rows[s+str(h)] for s in "fjl")
        if F(f["early"][-1])<max(F(q["early"][-1]) for q in (j,l)):
            flags.append(["observation",h])
        z = F(f["early"][-1])
        report[h] = dict(best=float(z),fixed=float(max(map(F,f["fixed"]))),
                         unaided=float(F(f["fixed"][0])),early_bonus=float(z-max(map(F,f["fixed"]))),
                         training_gain=float(z-F(f["fixed"][0])),loads=float(F(f["execution"]["loads"])),
                         sense_gain=float(z-F(f["positive"])),bill=float(F(f["enrolment"])))
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=len(PARTS),report=report)


if __name__=="__main__":
    submit("lastlaw",PARTS,["signmix.json","reset-plan.md","test_stop.py","reset.py","stop.py"],
           evaluate,review)
