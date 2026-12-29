"""Distinguish a switching receiver from a transmitting one at equal priors."""
from fractions import Fraction as F
from functools import lru_cache


def choose(n, q, may_switch=True):
    """Optimal noiseless action record. State is a pair of unnormalized weights.

    For a fixed launch bit, repeating or changing a known switch only relabels
    the response. Both first actions are fair.
    """
    @lru_cache(None)
    def value(left, a, b):
        if not left:
            return max(a,b)
        options = []
        for change in range(1+int(may_switch)):
            v = 0
            for sign in (-1,1):
                v += value(left-1, a*(1+sign*q)/2, b*(1+(-1)**change*sign*q)/2)
            options.append(v)
        return max(options)
    return value(n,F(1,2),F(1,2))


def majority(q):
    """Odd lengths. Return 2*success-1 as an exact integer ratio."""
    # Add q*binom(2k,k)*[p(1-p)]**k to the advantage on step k.
    factor = (1-q*q)/4
    a,b = factor.numerator,factor.denominator
    total,den,term = 0,q.denominator,1
    k = 0
    while True:
        total = total+q.numerator*term
        yield 2*k+1,total,den
        total *= b
        den *= b
        term = term*(4*k+2)*a//(k+1)
        k += 1


def count(n,q):
    if n==0:
        return F(1,2)
    for k,a,b in majority(q):
        if k >= n-(n%2==0):
            return F(a+b,2*b)


def crossing(q):
    """First chance at least 19/20 using an odd number of transitions."""
    if not 0<=q<=1:
        raise ValueError("persistence")
    if q==0:
        return None
    prev = (0,1)
    for k,a,b in majority(q):
        if 10*a>=9*b:
            x,y = prev
            return k,F(x+y,2*y),F(a+b,2*b)
        prev = (a,b)
