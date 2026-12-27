"""Local crossover, then inference from two returned pairs and a delayed record."""
from fractions import Fraction as F
from math import comb
from scipy.stats import binom
from .cross import score


def route(tape, setting, mode="source"):
    """Read at sites -2 and +2. The source sends slots 0,1 then 2,3.

    Each receiver in the leak control holds both conditional answers locally.
    The isolated control uses one address only. Readings are committed before
    an independent copy of the setting reaches the joint recorder.
    """
    if mode not in ("source","isolated","leak"):
        raise ValueError(mode)
    raw = []
    for phase in (0,1):
        # Each entry is (site, velocity, payload). Two steps to the junction.
        slots = tape[2*phase:2*phase+2]
        packets = [(-2,1,slots[0]),(2,-1,slots[1])]
        for tick in range(4):
            if tick==2:
                side = setting if phase and mode=="leak" else 0
                if not (phase and setting):
                    packets = [(x,-u,y) for x,u,y in packets]
            packets = [(x+u,u,y) for x,u,y in packets]
        for port,(x,u,y) in enumerate(sorted(packets)):
            if x!=4*port-2:
                raise ArithmeticError("missed detector")
            # A local copy of each table is supplied for detector-only controls.
            raw.append(y if mode=="source" else slots[port^side])
    return tuple(raw),setting


def read(raw,record):
    if record is None:
        return 0
    return (2*record-1)*score(raw)


def cdf(n,p,k):
    """Integer recurrence for P(Bin(n,p) <= k)."""
    if k<0:
        return F(0)
    if k>=n or not p:
        return F(1)
    if p==1:
        return F(0)
    a,d = p.numerator,p.denominator
    b = d-a
    term = total = b**n
    for j in range(k):
        term = term*(n-j)*a//((j+1)*b)
        total += term
    if term!=comb(n,k)*a**k*b**(n-k):
        raise ArithmeticError("binomial tail")
    return F(total,d**n)


def cap(x,y,d):
    """First sufficient informative count, then first cap for this rule."""
    if x>=y or not d:
        return None
    # Floating proposals followed by exact inequalities and earlier checks.
    # A randomized threshold is a lower bound for all earlier strict thresholds.
    def trial(k):
        h = int(binom.isf(.01,k,float(x)))
        while cdf(k,x,h)<F(99,100):
            h += 1
        while cdf(k,x,h-1)>=F(99,100):
            h -= 1
        fp = 1-cdf(k,x,h)
        miss = cdf(k,y,h)
        coin = (F(1,100)-fp)/(1-fp-cdf(k,x,h-1))
        return h,fp,miss,miss-coin*(miss-cdf(k,y,h-1))

    lo,hi = 0,1
    while trial(hi)[3]>F(1,200):
        lo,hi = hi,2*hi
    while hi>lo+1:
        mid = (hi+lo)//2
        if trial(mid)[3]>F(1,200):
            lo = mid
        else:
            hi = mid
    if trial(hi-1)[3]<=F(1,200):
        raise ArithmeticError("lower certificate")
    k = hi
    h,fp,miss,_ = trial(k)
    while miss>F(1,200):
        k += 1
        h,fp,miss,_ = trial(k)

    def risk(n):
        return miss+(1-miss)*cdf(n,d,k-1)

    lo,hi = k-1,k
    while risk(hi)>F(1,100):
        lo,hi = hi,2*hi
    while hi>lo+1:
        mid = (lo+hi)//2
        if risk(mid)>F(1,100):
            lo = mid
        else:
            hi = mid
    if not risk(hi)<=F(1,100)<risk(hi-1):
        raise ArithmeticError("wrong deadline")
    return dict(informative=k,accept_at=h+1,blocks=hi,alpha=float(fp),
                beta_if_filled=float(miss),beta=float(risk(hi)),preceding=float(risk(hi-1)))
