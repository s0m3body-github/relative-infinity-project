"""Plan from a prior and instantaneous local records. No fitting on other lives."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd

from .cell import COMMANDS, D, WAIT, branch, live

STATES = tuple(product(range(1,9),repeat=2))


def support():
    states = set(STATES)
    counts = [len(states)]
    while states:
        states = {(x,y) for e,m in states for o in (0,1)
                  for x,y,_ in live(3,e,m,0,o)}
        counts.append(len(states))
    return counts


@lru_cache(None)
def passive(pulse,e,m,h,years=False):
    if not h:
        return F(int(not years))
    return sum((n*(years+passive(pulse,x,y,h-1,years))
                for o in (0,1) for x,y,n in live(pulse,e,m,0,o)),F(0))/32


def normalized(raw):
    factor = gcd(*raw)
    return tuple(x//factor for x in raw)


class Planner:
    """Exact finite search. Two masses per candidate gate, labelled by local polarity."""

    def __init__(self, pulse, gates=(14,), years=False, fresh=False):
        self.pulse = pulse
        self.gates = gates
        self.years = years
        self.fresh = fresh
        self.memo = {}
        self.laws = {}

    def outcomes(self,e,m,op):
        key = (e,m,op)
        if key not in self.laws:
            rows = {}
            for i,q in enumerate(self.gates):
                for x,y,w,z in branch(self.pulse,e,m,q,*op):
                    rows.setdefault((x,y),[0]*(2*len(self.gates)))[2*i:2*i+2] = w,z
            self.laws[key] = [(x,y,tuple(v)) for (x,y),v in rows.items()]
        return self.laws[key]

    def posterior(self,e,m,prior,op,x,y):
        for a,b,likelihood in self.outcomes(e,m,op):
            if (a,b) == (x,y):
                return normalized(tuple(i*j for i,j in zip(prior,likelihood)))
        raise ValueError("unreachable return")

    def decide(self,e,m,h,prior):
        key = (e,m,h,prior)
        if key in self.memo:
            return self.memo[key]

        def choose(r,f,y):
            values = []
            for c in COMMANDS:
                count = 0
                for a,b,law in self.outcomes(e,m,(r,f,y,c)):
                    raw = tuple(i*j for i,j in zip(prior,law))
                    total = sum(raw)
                    if not total:
                        continue
                    if h == 1:
                        count += total
                        continue
                    if self.years:
                        count += total*D**(h-1)
                    if self.fresh:
                        # Uniform reorientation at each boundary, gate rate unchanged.
                        raw = tuple(x for i in range(0,len(raw),2)
                                    for x in (raw[i]+raw[i+1],)*2)
                    post = normalized(raw)
                    future = max(self.decide(a,b,h-1,post)[0])
                    value,rem = divmod(future*total,sum(post))
                    if rem:
                        raise ArithmeticError("noninteger conditional count")
                    count += value
                values.append(count)
            index = values.index(max(values))
            return values[index], COMMANDS[index]

        skip,command = choose(-1,0,0)
        buy,operations = 0,[]
        for r in (0,1):
            trials = []
            for f in (0,1):
                cells = [choose(r,f,y) for y in (0,1)]
                trials.append((sum(x for x,_ in cells),f,tuple(c for _,c in cells)))
            # Prefer flipping when the two operations tie, and skipping on a price tie.
            best,f,commands = max(trials)
            buy += best
            operations.extend((r,f,y,c) for y,c in enumerate(commands))
        record = (skip,buy), ((-1,0,0,command),), tuple(operations)
        self.memo[key] = record
        return record

    def pair(self,e,m,h,prior=(1,1)):
        return tuple(F(n,sum(prior)*D**h) for n in self.decide(e,m,h,prior)[0])
