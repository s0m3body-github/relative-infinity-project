"""Price the signal into just the last switch in the externally powered observer."""
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict

from ..receipts.bridge import transit
from .budget import mass


@lru_cache(None)
def move(j,loop,z):
    # After one reading on I and two on O, condition on agreement of the O pair.
    c,r = F(j,8),F(7,8)

    def gain(x,y):
        return sum(w*max(F(mass(s,1),32)*(1+x*y)/2, F(mass(s,2),32) if loop else F(0))
                   for s,w in transit(z,0).items())

    def draw(x):
        # Posterior sign magnitude after the fourth reading.
        answers = [(x,1-r)]
        for t in (c,-c):
            if 1+x*t:
                answers.append((abs((x+t)/(1+x*t)), r*(1+x*t)/2))
        return answers

    rows = []
    for y in (F(0),2*c/(1+c*c)):
        left = sum(w*gain(u,y) for u,w in draw(c))
        right = sum(w*gain(c,v) for v,w in draw(y))
        rows.append((left,right))
    # Price ignoring the signal when allocating the last slot. Both signs
    # still reach the terminal controller. The first three must have returned.
    p = (1-c*c)/2
    regret = [p*(max(rows[0])-rows[0][i])+(1-p)*(max(rows[1])-rows[1][i]) for i in (0,1)]
    return min(regret)*r**3,rows


def branch(j,loop,z):
    hist = {z:F(1)}
    for _ in range(3):
        following = defaultdict(F)
        for t,a in hist.items():
            for s,w in transit(t,0).items():
                following[s] += a*w
        hist = following
    losses = {t:(a,*move(j,loop,t)) for t,a in hist.items() if move(j,loop,t)[0]}
    return sum((a*d for a,d,_ in losses.values()),F(0)),losses
