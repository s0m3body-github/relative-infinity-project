"""Exhaustive decision tables, LP and independent difference probabilities."""
from fractions import Fraction as F
from itertools import product, islice
from .batch import submit,tests
from .overlap import at, envelope, lower, count_curve, point

PARTS = [str(i) for i in range(24)]


def ratio(x,y,n):
    return abs(x-y)/n,*point(x/n,y/n)[1:]


def finite(a,b):
    # Three possible counts per gate. Arbitrary weights include non-Poisson cases.
    import numpy as np
    from scipy.optimize import linprog
    g = [(x*y,u*v) for x,u in zip(a,b) for y,v in zip(b,a)]
    n = sum(a)*sum(b)
    area = [(0,0)]
    for x,y in g:
        area += [(s+x,t+y) for s,t in area]
    complete = [ratio(x,y,n) for x,y in area]
    old = [point(x/n,y/n) for x,y in area]
    thresholds = [(0.,0.,0.)]
    previous = thresholds.copy()
    p=q=0
    for x,y in sorted(g,key=lambda z:F(*z),reverse=True):
        if x<=y:
            break
        p,q=p+x,q+y
        thresholds.append(ratio(p,q,n))
        previous.append(point(p/n,q/n))
    maxgap = lp = before = 0.
    curvature = []
    for k in (0,1):
        c,draft = envelope(previous,k),envelope(old,k)
        for gap in [x for x,y in c+draft]:
            before = max(before,abs(at(c,gap)-at(draft,gap)))
        hull = envelope(thresholds,k)
        brute = envelope(complete,k)
        for d in [x for x,y in hull+brute]:
            maxgap = max(maxgap,abs(at(hull,d)-at(brute,d)))
        v = hull[-1][0]
        if v:
            d = v*.6
            answer = linprog([z[1+k] for z in complete],A_eq=np.array([[1.]*512,[z[0] for z in complete]]),
                             b_eq=[1.,d],method="highs-ds")
            if not answer.success:
                raise ArithmeticError(answer.message)
            lp = max(lp,abs(answer.fun-at(hull,d)))
        curvature.append(len(hull)>2)
    return maxgap,curvature,lp,before


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.photons.test_overlap",
                     "foundations.agency.through.test_optics")
    from scipy.stats import skellam
    cases = residual = lp = 0
    miss = {}
    curved = [0,0]
    items = list(product((1,2,6,30),repeat=3))
    for a,b in islice(product(items,items),int(k),None,len(PARTS)):
        err,nonlinear,linear,old = finite(a,b)
        lp = max(lp,linear)
        if old>miss.get("old",0):
            miss = dict(a=a,b=b,old=old,after=err)
        cases += 1
        residual = max(err,residual)
        for w in (0,1):
            curved[w] += nonlinear[w]
    checked = 0
    split = [0,0]
    example = {}
    discrepancy = 0.
    for i,j in islice(product(range(-5,12),range(-6,6)),int(k),None,len(PARTS)):
        b = 2.**i
        a = b+2.**j
        z = count_curve(a,b)
        p,q = skellam.sf(0,a,b),skellam.cdf(-1,a,b)
        discrepancy = max(discrepancy,*[abs(c-d) for c,d in zip(point(p,q),z[-1])])
        v = z[-1][0]
        for kind in (0,1):
            h = envelope(z,kind)
            for d,cost in h:
                if cost+1e-10<lower(d,v)[kind]:
                    raise ArithmeticError("overlap inequality")
            if v>1e-7:
                gap,d = max((x*z[-1][1+kind]/v-y,x) for x,y in h)
                if gap>1e-8:
                    split[kind] += 1
                    if gap>example.get(str(kind),{}).get("gap",0):
                        example[str(kind)] = dict(high=a,low=b,gap=gap,d=d,v=v,
                                                 best=at(h,d),majority=d*z[-1][1+kind]/v)
        checked += 1
    flags = ["arithmetic"] if max(residual,lp)>1e-7 or discrepancy>1e-9 else []
    return dict(flags=flags,finite=cases,curved=curved,lp=lp,exhaustive=residual,miss=miss,poisson=checked,
                difference=discrepancy,split=split,example=example)


def review(rows):
    data = [rows[k] for k in PARTS]
    def total(name):
        return sum(m[name] for m in data)
    def pair(name):
        return [sum(m[name][j] for m in data) for j in (0,1)]
    examples = {str(j):max((m["example"].get(str(j),{}) for m in data),
                            key=lambda r:r.get("gap",0)) for j in (0,1)}
    prior = max((m["miss"] for m in data),key=lambda r:r.get("old",0))
    return dict(flags=[] if total("finite")==4096 and total("poisson")==204 and
                abs(prior["old"]-.352002673957148)<1e-12 else ["coverage"],
                prior=prior,exhaustive=max(m["exhaustive"] for m in data),
                finite=total("finite"),poisson=total("poisson"),tests=rows["tests"]["tests"],
                maps=total("finite")*512,curved=pair("curved"),split=pair("split"),examples=examples,
                lp=max(m["lp"] for m in data),difference=max(m["difference"] for m in data))


if __name__=="__main__":
    submit("lightlimit",PARTS,["overlap.py","test_overlap.py","../optics.py",
                            "../test_optics.py"],evaluate,review)
