"""Operate the two-decision assay with and without feedback to the question."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement

from ..odds.finance import front, sum_front, scale, mix
from .station import BASE, LOCK, SELECT, returns

ACTIONS = ((1,0),(0,1))


def union(rows):
    return front(p for row in rows for p in row)


def ask(b,label,points):
    return sum_front(scale(points,x,y) for x,y in returns(b,label))


@lru_cache(None)
def offered(b,labels,n):
    if n == 0:
        return ACTIONS
    prior = offered(b,labels,n-1)
    return union(ask(b,label,prior) for label in labels)


@lru_cache(None)
def prepared(b,plan):
    if not plan:
        return ACTIONS
    return ask(b,plan[-1],prepared(b,plan[:-1]))


@lru_cache(None)
def schedules(b,labels,n):
    # Given the regime, permutations of an open schedule induce equivalent records.
    return union(prepared(b,"".join(x)) for x in combinations_with_replacement(labels,n))


def loss(points,n,cost):
    u,v = cost,4-cost
    den = BASE**n
    value,q,_,_,_ = mix(scale(points,u,v),(den*u,den*v))
    return F(value,den),q


def support(b,labels,n,cost,q):
    """Independent recursion on the two error weights at one support."""
    @lru_cache(None)
    def visit(h,x,y):
        if not h:
            return min(x,y)
        return min(sum(visit(h-1,x*i,y*j) for i,j in returns(b,key)) for key in labels)
    x,y = cost*(q.denominator-q.numerator),(4-cost)*q.numerator
    return F(visit(n,x,y),q.denominator*BASE**n)


def compare(b,n,cost):
    equal = prepared(b,"E"*n)
    locked = offered(b,LOCK,n)
    raw = dict(equal=equal, locked=locked, open_lock=schedules(b,LOCK,n),
               single=union(prepared(b,k*n) for k in "E"+LOCK),
               fixed_gate=union([equal,locked]), fixed_open=union([equal,schedules(b,LOCK,n)]),
               free=offered(b,SELECT,n), schedule=schedules(b,SELECT,n))
    result = {}
    for key,points in raw.items():
        value,q = loss(points,n,cost)
        result[key] = value
        if key in ("free","locked"):
            result[key+"_q"] = q
            if value != support(b,SELECT if key=="free" else LOCK,n,cost,q):
                raise ArithmeticError("support")
    r = result
    if not (r["free"]<=r["schedule"]<=r["fixed_open"]<=r["single"]<=r["equal"]
            and r["free"]<=r["fixed_gate"]<=min(r["locked"],r["fixed_open"])
            and r["locked"]<=r["open_lock"] and r["fixed_open"]<=r["open_lock"]):
        raise ArithmeticError("menu")
    if b<=F(1,2) and r["free"]!=r["equal"]:
        raise ArithmeticError("simulable")
    return result
