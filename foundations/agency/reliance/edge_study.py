"""Two stations. Search all priors, then operate one installed mark at the boundary."""
from fractions import Fraction as F

from .batch import plain, submit, tests
from .audit import tree
from .channel import counts
from .edge import bounds, experiment, tape, advantage
from .plans import Planner

DRIFT = (F(7,100),F(0),F(1,32),F(1,2),F(13,194),F(3,44),
         *(F(1,16)+F(i,64*112) for i in range(65)))
PARTS = [f"c{i}" for i in range(len(DRIFT))]
PASSIVE = F(49,64)


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.reliance.test_edge")
    w = DRIFT[int(k[1:])]
    lo,hi = bounds(w)
    plans = [Planner(w,keep) for keep in (True,False)]
    flags = []
    cuts = tuple(plan.cut(2,6) for plan in plans)
    if cuts!=(lo,hi):
        flags.append("envelope")
    f = 1-14*w
    if (lo<hi)!=(f>0 and 7*f*f-1564*f+192>0):
        flags.append("separation")
    for d in (0,1):
        if tape(d)!=counts(3,d):
            flags.append("tape")
    p = (lo+hi)/2
    for prior in (F(1,2),lo,p,hi,F(13,14)):
        for plan in plans:
            v = plan.value(2,6,prior)
            if (v!=tree(2,6,prior,w,plan.keep) or v!=plan.value(2,6,1-prior)
                or v!=PASSIVE+advantage(w,prior,plan.keep)):
                flags.append(["value",str(prior),plan.keep])
    cells = []
    for slip in (F(0),F(1,64),F(1,16),F(1,2),F(1)):
        z = experiment(p,w,slip)
        if z!=experiment(1-p,w,slip,1) or z!=experiment(p,w,slip,prepared=True):
            flags.append("flip or preset")
        cells.append(dict(slip=slip,**z))
    base = cells[0]
    error = None
    if lo<hi:
        if not (base["score"]==plans[0].value(2,6,p)>PASSIVE==plans[1].value(2,6,p)
                and base["live"]<F(7,8) and base["replay"]<PASSIVE):
            flags.append("causal")
        error = (base["score"]-PASSIVE)/(base["score"]-cells[-1]["score"])
        if not 0<error<F(1,2) or experiment(p,w,error)["score"]!=PASSIVE:
            flags.append("error threshold")
    return plain(dict(flags=flags,w=w,cuts=cuts,p=p,passive=PASSIVE,cells=cells,
                      advantage=base["score"]-PASSIVE,error=error,
                      at_threshold=experiment(F(13,14),w),swap=experiment(1-p,w),
                      plans=[plan.path(2,6) for plan in plans],den=plans[0].unit**2))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    separated = [k for k in PARTS if rows[k]["error"]]
    if "c0" not in separated or "c1" in separated:
        flags.append("reference points")
    z = rows["c0"]
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=len(PARTS),
                strict=separated,example={k:z[k] for k in
                ("w","cuts","p","advantage","error","passive","swap")},actor=z["cells"][0])


if __name__=="__main__":
    submit("portcut",PARTS,["edge-plan.md","audit.py","plans.py","test_edge.py","edge.py"],
           evaluate,review)
