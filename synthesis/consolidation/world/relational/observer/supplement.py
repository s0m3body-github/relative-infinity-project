"""Early velocity records. Confusability is computed without presuming monotonicity."""
from fractions import Fraction as F
from math import pi, sin, sqrt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.spatial.distance import cdist
from scipy.special import ellipj
from ..reflector.batch import run, tests
from . import catalogue, deadline

HERE = catalogue.HERE
FILES = deadline.FILES+[HERE/f for f in ("deadline.py","test_supplement.py","observer-deadline.json",
                                         "supplement-protocol.md","supplement-push.json")]
CLOSE = .2
TIMES = tuple(range(0,13,2))
PARTS = ["tests","reports"]+[f"{q}-{t}" for q in deadline.SIZES for t in TIMES]


def velocity(g,w,t):
    v = deadline.speed(g)
    if w==g:
        return deadline.critical(v,t)[1]
    if t>=deadline.transit(g,w):
        return v if w>g else 0.
    m = deadline.prob(w)/deadline.prob(g)
    u = pi*v*t/2
    if w<g:
        relative = ellipj(u,m)[2]
    else:
        relative = ellipj(sqrt(m)*u,1/m)[1]
    return v*(1-relative)/2


def direct(g,w,t):
    v = deadline.speed(g)
    a = (2/3)*deadline.prob(w)
    def rhs(s,y):
        return y[1],(pi*a*sin(pi*y[0]) if abs(y[0])<1. else 0.)
    if t==0:
        return 0.
    z = solve_ivp(rhs,(0,t),(1.,-v),method="DOP853",max_step=.018,
                  rtol=2.e-13,atol=2.e-15)
    if not z.success:
        raise ArithmeticError(z.message)
    return (v+z.y[1,-1])/2


def bounds(matrix):
    # A common point of all noise boxes exists exactly when every
    # coordinate range fits their diameter. Exhibit both a block and a code.
    if not np.isfinite(matrix).all():
        raise ValueError("nonfinite reading")
    d = cdist(matrix,matrix,metric="chebyshev")
    n = len(matrix)
    left = upper = 0
    block = [0,0]
    for j in range(n):
        far = np.flatnonzero(d[j,:j]>CLOSE)
        if len(far):
            left = max(left,int(far[-1])+1)
        if j-left>block[1]-block[0]:
            block = [left,j]
        nearest_rank = int(np.flatnonzero(d[j,:j+1]<=CLOSE)[0])
        if j-nearest_rank+1>upper:
            upper = j-nearest_rank+1
            pair = [nearest_rank,j]
    ids = np.arange(n)%upper
    bad = np.tril((ids[:,None]==ids[None,:]) & (d<=CLOSE),-1)
    sub = matrix[block[0]:block[1]+1]
    if bad.any() or np.max(np.ptp(sub,axis=0))>CLOSE:
        raise ArithmeticError("invalid witness")
    return dict(block=block,endpoints=pair,lower=len(sub),upper=upper,bits=(upper-1).bit_length(),
                nearest=float(np.min(abs(d-CLOSE))),inversions=int((np.diff(matrix,axis=0)<-1.e-10).sum()))


def worst(ppm):
    # The published brackets are disjoint. A connected report interval
    # can cross only a consecutive run of boundaries.
    cuts = [(F(a),F(b),n,s) for a,b,n,s in catalogue.CODES["cuts"]]
    diameter = F(2*ppm,10**6)
    best = []
    for i,(l,r,_,_) in enumerate(cuts):
        for j in range(i,len(cuts)):
            L,R,_,_ = cuts[j]
            if L-r<=diameter<=R-l:
                raise ArithmeticError("sharpen the bracket or classify exact ties")
            if R-l<diameter and j-i+1>len(best):
                best = [z[2:] for z in cuts[i:j+1]]
    words = catalogue.CODES["patterns"]
    if len(set(words))!=len(words):
        raise ArithmeticError("repeated word")
    return dict(ppm=ppm,words=len(best)+1,crossings=best,fixed=catalogue.band(ppm)["count"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_supplement")
    if part=="reports":
        rows = [worst(x) for x in (50,52)]
        return dict(rows=rows,flags=[] if [z["words"] for z in rows]==[2,3] else ["worst"])
    q,t = map(int,part.split("-"))
    gs,cuts,_,j = deadline.config(q)
    matrix = np.array([[velocity(g,w,t) for g in cuts] for w in gs])
    checks = [[float(matrix[k,j]),float(direct(cuts[j],gs[k],t))] for k in (j,j+1)]
    err = max(abs(a-b) for a,b in checks)
    answer = bounds(matrix)
    flags = []
    if err>=1.e-6:
        flags.append("integration")
    if answer["lower"]!=answer["upper"] or (t==0 and answer["upper"]!=len(gs)) or (
            t==12 and answer["lower"]!=1):
        flags.append("code")
    return dict(**answer,checks=checks,error=err,flags=flags)


def review(rows):
    a = [r for r in rows.values() if "block" in r]
    return dict(times=TIMES,table={q:[rows[f"{q}-{t}"]["upper"] for t in TIMES]
                                   for q in deadline.SIZES},
                smallest_margin=min(r["nearest"] for r in a),largest_defect=max(r["error"] for r in a),
                inversions=sum(r["inversions"] for r in a),
                flags=[] if len(a)==35 else ["coverage"])


if __name__=="__main__":
    run("observer-supplement",PARTS,FILES,evaluate,review)
