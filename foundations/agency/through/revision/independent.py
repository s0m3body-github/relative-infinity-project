"""Cross-check the learner on a named lane and optimize perfect inspections in integer weights."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb


@lru_cache(None)
def ways(s, d, u):
    # Fixed screen word, unnormalized sum over changed sets, uninspected lanes only.
    if u < 0 or u > s+d:
        return 0
    if s:
        return 7*ways(s-1,d,u-1)+ways(s-1,d,u)
    return comb(d,u)*7**(d-u)


@lru_cache(None)
def cost(s, d, u, b, first):
    if u <= 0 or u >= s+d or b >= s+d:
        return 0
    if b == 0:
        value = 0
        if s:
            value += s*min(7*ways(s-1,d,u-1), ways(s-1,d,u))
        if d:
            value += d*min(ways(s,d-1,u-1), 7*ways(s,d-1,u))
        return value
    values = []
    if s:
        values.append(7*cost(s-1,d,u-1,b-1,first)+cost(s-1,d,u,b-1,first))
    if d and (not first or not s):
        values.append(cost(s,d-1,u-1,b-1,first)+7*cost(s,d-1,u,b-1,first))
    return min(values)


@lru_cache(None)
def total(m, u, b, first=False):
    return sum(comb(m,s)*cost(s,m-s,u,b,first) for s in range(m+1))


def integer_risks(n, k, b):
    # Inspect the preselected set before taking any screens in the remaining group.
    unrevised = n-b
    blind = sum(comb(b,i)*total(unrevised,k-i,0) for i in range(b+1))
    return [F(blind, comb(n,k)*8**unrevised),
            *(F(total(n,k,b,f), comb(n,k)*8**n) for f in (False,True))]


def greedy_witness():
    for m in range(2, 14):
        for k in range(1, m//2+1):
            for b in range(1, m):
                for s in range(1, m):
                    v = cost(s,m-s,k,b,False)
                    positive = 7*cost(s-1,m-s,k-1,b-1,False)+cost(s-1,m-s,k,b-1,False)
                    if positive > v:
                        return dict(m=m, changed=k, checks=b, flagged=s,
                                    flagged_first=positive, optimal=v, weight=ways(s,m-s,k))
    raise ArithmeticError("no strict example")


def majority(n, p):
    dist = [F(1)]
    for _ in range(n):
        dist = [(1-p)*a+p*b for a,b in zip(dist+[0],[0]+dist)]
    return sum(dist[n//2+1:])


@lru_cache(None)
def others(changed, quiet, p):
    # Count screen disagreements among the other n-1 lanes by a forward filter.
    a = majority(9,p)
    q = a*(1-p)+p*(1-a)
    dist = [F(1)]
    for prob in [1-q]*changed+[q]*quiet:
        dist = [(1-prob)*x+prob*y for x,y in zip(dist+[0],[0]+dist)]
    return dist


def focal(n, k, b, p, length):
    risk = F(0)
    old, burst = majority(9,p), majority(length,p)
    for switch, count in enumerate([n-k,k]):
        if not count:
            continue
        dist = others(k-switch, n-k-(1-switch), p)
        w = 1-old if switch else old
        for d, mass in enumerate(dist):
            # Given the old correction is wrong, screening flags it with chance 1-p.
            picked_d = min(1,F(b,d+1))
            picked_a = max(0,F(b-d,n-d))
            risk += mass*count*w*(1-(1-p)*picked_d-p*picked_a)
    return (risk+b*burst)/n


def check_costs(entries):
    for z in entries:
        if [F(x) for x in z["risk"]] != integer_risks(32,z["k"],z["b"]):
            raise ArithmeticError("perfect inspection risk")


def check_tracking(entries):
    for z in entries:
        for name, p, length in (("primary", F(1,8),5), ("clean",F(0),5), ("noisy",F(1,4),5),
                                ("single",F(1,8),1), ("long",F(1,8),9)):
            item = z[name]
            risk = focal(32,item["k"],item["budget"],p,length)
            if float(1-risk) != item["corrected"]:
                raise ArithmeticError("focal estimate")
            if (8*(1-2*risk)**2 > F(25,4) and risk < F(1,2)) != (item["signed_margin"]>0):
                raise ArithmeticError("threshold")
