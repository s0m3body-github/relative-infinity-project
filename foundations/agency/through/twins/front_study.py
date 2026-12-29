"""Exhaustive asymmetric binary post-processing and independent convex comparison."""
from math import sqrt
from .batch import submit,tests
from .front import root,channels,biased,quantum_scan,lower,line,leakage,convex_check

PARTS = [str(n) for n in range(58)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.twins.test_front")
    n = int(k)
    if n<24:
        return channels(n)
    return biased(n-24) if n<41 else quantum_scan(n-41)


def review(rows):
    v = [rows[k] for k in PARTS]
    lp = convex_check(v[:24])
    leaks = [leakage(i/64) for i in range(33)]
    flags = [] if lp[0]>=-1e-9 and max(row["residual"] for row in leaks)<1e-12 else ["floor"]
    return dict(flags=flags,tests=rows["tests"]["tests"],p=root(),turn=1-4*root(),
                slope=line(1-4*root())/(1-4*root()),lp=lp,leaks=leaks,
                samples=[[x,lower(x)] for x in (0.,.1,.25,sqrt(2)-1,.5,.75,1.)],
                records=[sum(r["records"] for r in v[i:j]) for i,j in ((0,24),(24,41),(41,58))],
                gap=max(r["gap"] for r in v))


if __name__=="__main__":
    submit("twinfront",PARTS,["silent.md","frontier.md","front.py","core.py","test_front.py",
           "spin.py","route.py","../feedback/echo.py","../photons/pixels.py"],evaluate,review)
