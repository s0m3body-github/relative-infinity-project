"""Explore the cost in stored comparisons, observations and memory."""
from fractions import Fraction as F
from math import comb
from .batch import submit,tests
from .persistence import choose, count, crossing

PARTS = [str(i) for i in range(21)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.pulses.test_persistence")
    exponent,index = divmod(int(k),3)
    q = F(1,2**exponent)
    retained = [F(1),F(3,4),F(1,2)][index]
    r = q*retained
    n,lo,hi = crossing(r)
    flags = []
    if not lo<F(19,20)<=hi:
        flags.append("crossing")
    for h in range(1,11):
        # The adaptive bound is for clean raw signs with effective persistence r.
        if choose(h,r)!=count(h,r) or choose(h,r,False)!=F(1,2):
            flags.append("adaptive")
        p = (1+r)/2
        tail = sum(F(comb(h,j)*(1 if j*2==h else 2),2)*p**j*(1-p)**(h-j)
                   for j in range((h+1)//2,h+1))
        if tail!=count(h,r):
            flags.append("tail")
    states = n//2+2
    return dict(flags=flags,q=str(q),memory=str(retained),effective=str(r),
                comparisons=n,pulses=n+1,previous=float(lo),reached=float(hi),
                states=states,tally_bits=(states-1).bit_length(),n_r2=float(n*r*r))


def review(rows):
    by_rate = {}
    flags = []
    for k in PARTS:
        z = rows[k]
        s = z["effective"]
        if by_rate.setdefault(s,z["comparisons"])!=z["comparisons"]:
            flags.append("rate")
    return dict(flags=flags,tests=rows["tests"]["tests"],adaptive=10*len(PARTS),by_rate=by_rate)


if __name__=="__main__":
    submit("pulsecost",PARTS,["challenge.md","persistence.py","test_persistence.py"],evaluate,review)
