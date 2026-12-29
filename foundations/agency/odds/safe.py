"""Certify a rule against every nonnegative association, then break it."""
from fractions import Fraction as F

from .prior import BLIND, KEEPS, histories, expected, worst


def coupled(a,b,w,joint):
    """Same marginals w. The joint argument is P(training and deployment persist)."""
    table = (1-2*w+joint, w-joint, w-joint, joint)
    if min(table) < 0:
        raise ArithmeticError("invalid coupling")
    return sum(x*y for x,y in zip(table,(3*a,1-a,3*b,1-b)))


def protect(n,loss):
    flags = []
    data,total = histories(n,loss)
    remaining = total
    bought = []
    for x,y in sorted(data.values(),key=lambda z:F(z[1],z[0]),reverse=True):
        cost = x+3*y
        take = min(F(1),F(remaining,cost))
        bought.append((x*take,y*take))
        remaining -= take*cost
        if not remaining:
            break
    a,b = (sum(row)/total for row in zip(*bought))
    d = b-a
    # Dual bound, valid for every decision table on the raw histories.
    price = F(y-x,x+3*y)
    slack = sum((max(0,(j-i)-price*(i+3*j)) for i,j in data.values()), F(0))
    upper = price+slack/total
    if not isinstance(upper,F):
        raise ArithmeticError("non-rational support")
    if not (a+3*b == 1 and 0 <= d == upper <= F(1,3)):
        flags.append("support")
    risks = {}
    for keep in KEEPS:
        for i in range(17):
            w = F(i,16)
            joint = keep*w+(1-keep)*w*w
            loss0 = coupled(a,b,w,joint)
            blind = (1-w)*a+w*b
            if (loss0 != expected(a,b,w,keep)
                    or loss0 != BLIND-4*d*((w-BLIND)**2+keep*w*(1-w))
                    or coupled(blind,blind,w,joint) != expected(a,b,w,F(0))):
                flags.append("regret")
        risks[keep] = worst(a,b,keep)
        if risks[keep][0] > BLIND or (n and keep and risks[keep][0] == BLIND):
            flags.append("worst")
    extreme = coupled(a,b,BLIND,F(1,2))
    epsilon = F(1,10**9)
    slight = coupled(a,b,BLIND,BLIND**2-epsilon)
    if extreme != BLIND+d/4 or slight != BLIND+4*d*epsilon:
        flags.append("dependence")
    return dict(flags=flags, act=(a,b), d=d, cut=F(y,x), coin=take, dual=price,
                certificate=upper,
                extreme=extreme, slight=slight, risk=risks)
