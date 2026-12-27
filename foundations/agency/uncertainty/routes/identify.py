"""Online receiver and independent optimization of a signed route report."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb


class Name:
    def __init__(self,m,start=0,fallback=0):
        self.m = m
        self.start = start
        self.index = 0
        self.fallback = fallback
        self.first = None

    @property
    def port(self):
        return (self.start+self.index)%self.m if self.index<self.m else None

    def hear(self,sign):
        if self.port is None or sign not in (0,1):
            raise ValueError(sign)
        if self.first is None:
            self.first = sign
        elif sign!=self.first:
            self.index += 1
            self.first = None

    def report(self):
        return self.port,self.fallback if self.first is None else self.first


def before(i,t):
    """Probability of having discarded i wrong ports by tick t."""
    if t<2*i:
        return F(0)
    return 1-F(sum(comb(t-i,j) for j in range(i)),1<<(t-i))


def rates(m,t):
    route = sum(before(i,t) for i in range(m))/m
    seen = sum(before(i,t-1) for i in range(m))/m
    return route,(route+seen)/2,(1+seen)/2


def curve(m,t):
    return [rates(m,i)[1] for i in range(t+1)]


@lru_cache(maxsize=None)
def optimum(state,t):
    """Best expected maximum likelihood ratio, measured under the fair null."""
    if not state:
        return F(0)
    if not t:
        return F(1<<state[0])
    scores = []
    for i,k in enumerate(state):
        if i and state[i-1]==k:
            continue
        rest = state[:i]+state[i+1:]
        hit = optimum(tuple(sorted((*rest,k+1),reverse=True)),t-1)
        scores.append((hit+optimum(rest,t-1))/2 if k else hit)
    return max(scores)


def greedy(state,t):
    """Formula for all live states, independently of the optimizer."""
    value = F(0)
    for i,k in enumerate(state):
        wait = sum(x>0 for x in state[:i])
        # Each previously touched port has already paid for its first sign.
        value += ((1<<k)*before(i,t+wait) if k else
                  before(i,t+wait)+before(i,t+wait-1))
    return value


def fixed(m,t):
    """Exact best preassigned allocation at every budget, scaled by 2^t."""
    row = [0]*(t+1)
    for _ in range(m):
        nxt = [1]
        for j in range(1,t+1):
            # Score the first still viable address in the selected order.
            nxt.append((2<<j)+max(((1<<k)-2)*row[j-k] for k in range(1,j+1)))
        row = nxt
    return [F(v,2*m*(1<<j)) for j,v in enumerate(row)]


def allocation(seq):
    live = F(1)
    value = F(0)
    for k in sorted(seq,reverse=True):
        prob = F(2,1<<k) if k else F(1)
        value += live*prob*(1<<k)
        live *= 1-prob
    return value/(2*len(seq))
