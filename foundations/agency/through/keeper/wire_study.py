"""Delayed communication, records at the actor and attacks on the measurement."""
from fractions import Fraction as F
from .batch import submit,tests
from .wire import trial

PERSIST = tuple(F(x) for x in ("0","1/2","3/4","9/10","19/20","99/100","1"))
STEPS = (1,3,7,8,15,16)
PARTS = [str(n) for n in range(len(PERSIST)*len(STEPS))]
MODES = ("live","sealed","together","substitute","one","both","forged")


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.keeper.test_wire")
    i,j = divmod(int(k),len(STEPS))
    c,n,v = PERSIST[i],STEPS[j],F(7,10)
    error = 0.
    results = []
    for gap in (0,1,3,8):
        for d in (6,8,12,16):
            for slack in (None,d-1,d,d+1):
                a = {m:trial(n,v,c,gap,d,slack,m) for m in MODES}
                error = max(error,*(r["error"] for r in a.values()),
                            *(abs(a["live"][s]-a["sealed"][s]) for s in ("raw","decoded","correlation")))
                if d==8 and slack!=d+1:
                    results.append(dict(gap=gap,slack=slack,live=a["live"]["decoded"]))
                if gap==0 and d==slack==8:
                    example = a
    return dict(flags=[] if error<1e-11 else ["delivery"],c=str(c),n=n,
                error=error,examples=example,delays=results,count=64*len(MODES))


def review(rows):
    a = [rows[k] for k in PARTS]
    return dict(flags=[],tests=rows["tests"]["tests"],cases=sum(r["count"] for r in a),
                example=a[-1]["examples"],error=max(r["error"] for r in a),
                movement=[[r["c"],r["examples"]["live"]["decoded"]] for r in a if r["n"]==16])


if __name__=="__main__":
    submit("wire",PARTS,["wire.py","test_wire.py","bit.py","keepbit.json","audit.md",
                         "../twins/route.py","../twins/spin.py","../feedback/echo.py",
                         "../photons/pixels.py"],evaluate,review)
