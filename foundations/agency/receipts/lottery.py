"""Check a compact policy, with rewards computed from the actual stored sign."""
from fractions import Fraction as F
from .use import replay, training
from .bridge import transit, STATION, ADMIT, BENEFIT
from .sides import price_interval, payoff, TASKS
from .front import survival
from .contacts import H


def simple(w, buy):
    h = 1
    live = contrast = broken = F(0)
    for charge, mass in ((0,1-buy),(1,buy)):
        for state, chance in transit((2,4), charge).items():
            for z, low, high in [(0,1-STATION,1-STATION)]+[
                    (z, STATION*x, STATION*y) for z,x,y in training(H)]:
                if charge:
                    rule = ("keep","send") if state[0] == 5 and z == 1 else "send"
                else:
                    rule = "keep" if state[0] == 6 else "send"
                x,y,s = replay(state,h,H,False,rule)
                u,v = (1-w)*low,w*high
                contrast += mass*chance*(u*x+v*y)
                broken += mass*chance*(u+v)*((1-w)*x+w*y)
                live += mass*chance*(u+v)*s
    a,b = survival((2,4),h,H,False,False,w)["skip"][0]
    return dict(s=live, c=contrast, baseline=[a,b], life=live-a, contrast=contrast-b,
                birth=float((contrast-b)*ADMIT**2*BENEFIT), broken=broken-b)


def control(buy):
    lo, hi = F(3,4), F(7,9)
    start, stop = simple(lo,buy), simple(hi,buy)
    # From the right, the protected untrained score has the same value but lower survival.
    floor = F(9,64)
    end = hi
    for x,y in ((start["s"]-floor,stop["s"]-floor),(start["contrast"],stop["contrast"])):
        if x <= 0:
            end = lo
        elif y <= 0:
            end = min(end, lo+x*(hi-lo)/(x-y))
    return dict(at=simple(F(217,288),buy), end=end, left=start, right=stop)


def common(k, lo, hi):
    args = TASKS[k][:-1]
    s = survival(*args,(lo+hi)/2)["skip"][0][0]
    left, right = (price_interval(survival(*args,w),s) for w in (lo,hi))
    if left is None or right is None:
        return None
    price = max(left[0],right[0])
    if any(v is not None and price > v for v in (left[1],right[1])):
        return None
    return price


def fixed(k, example):
    codes = [(mode, tuple(z if isinstance(z,str) else tuple(z) for z in tree))
             for mode,tree in example["policies"]]
    w = F(example["at"])
    a,b = (payoff(TASKS[k][:-1],code,w) for code in codes)
    limits = list(map(F,example["floor"]))
    def diff(t):
        return [(1-t)*x+t*y-z for x,y,z in zip(a,b,limits)]
    if [v+x for v,x in zip(diff(F(example["right_weight"])),limits)] != list(
            map(F,example["attained"])):
        raise ArithmeticError("policy replay")
    for bits in range(4):
        for i in range(2**bits+1):
            t = F(i,2**bits)
            gain = diff(t)
            if min(gain) > 0:
                return dict(w=w,bits=bits,weight=t,gain=gain)
    return None
