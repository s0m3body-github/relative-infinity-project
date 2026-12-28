"""Distinguish a changed population from a change carried by an individual."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache

from .cell import D
from .forward import visible
from .planner import Planner,normalized
from .selection import RULES,targeted

REPORT = tuple((r,1,y,r) for r in (0,1) for y in (0,1))
SPECIAL = {"bias":[targeted("prefer0")],"fair":[targeted("prefer0"),targeted("prefer1")],
           "report":[REPORT], "constant":[targeted("constant")]}


def first(rules,read):
    mass = Counter()
    for coin,rule in enumerate(rules):
        for op in rule:
            r,_,y,_ = op
            key = {"none":0,"all":(r,y),"hit":y,"orientation":coin}[read]
            for k in (0,1):
                for (e,m),n in visible(6,3,8,k,14,op).items():
                    mass[e,m,key,k] += n*(2//len(rules))
    return [(e,m,(mass[e,m,z,0],mass[e,m,z,1])) for e,m,z in {u[:3] for u in mass}]


def rates(groups):
    return tuple(F(sum(p[k] for _,_,p in groups),2*D) for k in (0,1))


def score(agent,groups,debit):
    return sum((F(sum(mass),4*D)*max(agent.pair(e-debit,m,7,normalized(mass)))
                for e,m,mass in groups if e>debit),F(0))


def trial(read,debit,balanced,chosen):
    agent = Planner(6)
    best = F(-1)
    count = 0
    candidates = [SPECIAL[chosen]] if chosen else ([r] for r in RULES[3:])
    for rules in candidates:
        groups = first(rules,read)
        if balanced and rates(groups)[0]!=rates(groups)[1]:
            continue
        count += 1
        value = score(agent,groups,debit)
        if value>best:
            best,kept,winning = value,groups,rules

    @lru_cache(None)
    def future(e,m,k,p,h):
        if not h:
            return 1
        (skip,buy),off,on = agent.decide(e,m,h,p)
        total = 0
        for op in on if buy>skip else off:
            for (x,y),n in visible(6,e,m,k,14,op).items():
                post = agent.posterior(e,m,p,op,x,y)
                total += n*future(x,y,k,post,h-1)
        return total

    by_wire = [F(sum(mass[k]*future(e-debit,m,k,normalized(mass),7)
                     for e,m,mass in kept if mass[k] and e>debit),2*D**8) for k in (0,1)]
    flags = []
    if sum(by_wire)/2!=best:
        flags.append("conditional reproduction")
    return dict(flags=flags,read=read,debit=debit,balanced=balanced,name=chosen,
                rule=winning,first=list(map(str,rates(kept))),births=list(map(str,by_wire)),
                pooled=str(best),percent=[float(x*100) for x in (*by_wire,best)],cases=count)
