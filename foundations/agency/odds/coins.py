"""Exhaust finite local response tables, preserving all permitted order choices."""
from fractions import Fraction as F
from math import comb
from .prior import histories


def residue(n,bits):
    return [j for j in range(1+2**bits) if (4*j*16**n-2**bits*128**n)%7 == 0]


def totals(groups, ceiling, mass=0, sense=0, plan=()):
    if not groups:
        yield mass,sense,plan
        return
    key, x, y, limit = groups[0]
    for k in range(min(limit,(ceiling-mass)//(x+3*y))+1):
        yield from totals(groups[1:],ceiling,mass+k*(x+3*y),sense+k*(y-x),plan+(k,))


def solve(n,loss,bits,ordered):
    """For each matching partial cost keep the largest response. All weights integral."""
    rows,denominator = histories(n,loss)
    target = denominator*2**bits
    groups = []
    for (u,v),(x,y) in rows.items():
        ways = comb(n,u)*comb(n-u,v) if ordered else 1
        if x%ways or y%ways:
            raise ArithmeticError("word mass")
        groups.append(((u,v),x//ways,y//ways,ways*2**bits))
    left,right = [],[]
    a = b = 1
    for g in sorted(groups,key=lambda g:-g[-1]):
        if a < b:
            left.append(g)
            a *= 1+g[-1]
        else:
            right.append(g)
            b *= 1+g[-1]
    if a > b:
        left,right = right,left
    partial = {}
    for value,score,plan in totals(left,target):
        if value not in partial or partial[value][0] < score:
            partial[value] = score,plan
    best = None
    for value,score,plan in totals(right,target):
        z = partial.get(target-value)
        if z and (best is None or z[0]+score > best[0]):
            best = z[0]+score,z[1]+plan
    if best is None:
        return None
    # Reconstruct the two activation rates directly, before pooling worlds.
    rule = {g[0]: k for g,k in zip(left+right,best[1]) if k}
    active = []
    for world in (0,1):
        total = F(0)
        for (u,v),k in rule.items():
            mult = comb(n,u)*comb(n-u,v) if ordered else 1
            total += rows[u,v][world]*F(k,mult*target)
        active.append(total)
    x,y = active
    if x+3*y != 1 or y-x != F(best[0],target):
        raise ArithmeticError("reconstruction")
    if loss and rule.get((0,0),0) not in residue(n,bits):
        raise ArithmeticError("silent")
    return dict(d=y-x,act=active,choices=rule)
