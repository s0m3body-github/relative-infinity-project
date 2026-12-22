"""Outward rational brackets for the profile integral. Trusts the speed table.

Run speed.py first to regenerate all transfer values. This program also
rechecks the inequalities in speed.py before forming the speed slabs.
"""
from fractions import Fraction as Q
import json
from math import factorial
from pathlib import Path
import edges
from edges import up, down, trig
import speed

STEP = 100000
EPS = Q("0.01")


def small_exp(x, upper):
    if not 0 <= x < 1:
        raise ArithmeticError("small exponential")
    t = sum(x**j/factorial(j) for j in range(14))
    return up(t + x**14*15/factorial(14)/(15-x)) if upper else down(t)


def tanh(x, upper):
    e = small_exp(2*x, upper)
    return (up if upper else down)((e-1)/(e+1))


def point(row, sign):
    u = row["radius"]*sign
    return tuple(Q(row[k]+u, speed.L) for k in ("a","h"))


def speeds(row):
    return tanh(point(row,-1)[1],False), tanh(point(row,1)[1],True)


def optical(row, upper):
    a,h = point(row,1 if upper else -1)
    if not Q(".19") < a < Q(".30") or not 0 < h < Q(".105"):
        raise ArithmeticError("parameter box")
    j = 4 if upper else 3
    rnd = up if upper else down
    c = rnd(trig(a/2,1,j)/trig(a/2,0,j+1))
    gamma = rnd((small_exp(h,upper)+1/small_exp(h,not upper))/2)
    return c, rnd(trig(a,1,j)*gamma)


def resolution(row):
    c,k = optical(row,False)
    C,K = optical(row,True)
    if k*47 <= 1:
        raise ArithmeticError("tail monotonicity")
    # The lost opposite-edge increment for d<=1 is at most 4 C K exp(-47 k).
    tail = up(4*C*K/edges.exp_lower(47*k))
    def below(n):
        d = Q(n,STEP)
        return Q(10,3)*C*tanh(K*d/2,True) < 2*EPS
    def above(n):
        d = Q(n,STEP)
        w = down(c*tanh(k*d/2,False))
        return Q(5,3)*(2*(w-w**3/3)-tail) > 2*EPS
    def split(left):
        lo,hi = 0,STEP
        while hi-lo>1:
            mid = (lo+hi)//2
            if left(mid):
                lo = mid
            else:
                hi = mid
        return lo,hi
    lo = split(below)[0]
    hi = split(lambda n:not above(n))[1]
    if not (0 < lo < hi <= STEP and below(lo) and above(hi)):
        raise ArithmeticError("resolution bracket")
    return Q(lo,STEP),Q(hi,STEP)


def integrate(cells):
    if not all(c["margin"]>0 and c["height"]>0 for c in cells):
        raise ArithmeticError("unverified disc")
    left,right = map(speeds, cells[-2:])
    if not left[0] < left[1] < right[0] < right[1]:
        raise ArithmeticError("endpoint order")
    slabs = [(*speeds(c),*resolution(c)) for c in cells[:-2]]
    cuts = sorted({*left,*right,*(v for s in slabs for v in s[:2]
                               if left[0]<v<right[1])})
    lower = upper = 0
    for p,q in zip(cuts,cuts[1:]):
        active = [s for s in slabs if s[0]<=p and q<=s[1]]
        if not active:
            raise ArithmeticError("uncovered speed")
        upper += up((q-p)/((1+p)*min(s[2] for s in active)))
        if left[1]<=p and q<=right[0]:
            lower += down((q-p)/((1+q)*max(s[3] for s in active)))
    def rounded(pair):
        return [pair[0]*10**9//1,-((-pair[1])*10**9//1)]
    return dict(left=rounded(left),right=rounded(right),slabs=len(cuts)-1,
                displacement=rounded([min(s[2] for s in slabs),max(s[3] for s in slabs)]),
                integral=rounded([lower,upper]))


def main():
    rows = json.loads((Path(__file__).parent / "data/speed.json").read_text())
    cells = speed.audit(rows)["cells"]
    for i, name in enumerate(("coarse","fine")):
        print(name, json.dumps(integrate(cells[i::2])))
    print("Both rational enclosures passed. All endpoints in units of 10^-9.")


if __name__=="__main__":
    main()
