"""Thresholds for a fixed number of trials with a per-history conditional ceiling."""
from fractions import Fraction as F
from math import comb,sqrt

TAU = F(108,10**7)
PENALTY = 3*(TAU+TAU**2)


def at_least(n,k,a,b,m):
    """Is the upper binomial tail at a/b at least 1/m?"""
    return m*sum(comb(n,j)*a**j*(b-a)**(n-j) for j in range(k,n+1))>=b**n


def critical(n,k,m,unit=10**9):
    lo,hi = 0,unit
    while lo+1<hi:
        mid = (lo+hi)//2
        if at_least(n,k,mid,unit,m):
            hi = mid
        else:
            lo = mid
    return F(lo,unit)


def region(s):
    v = max(0.,(s-2)/2)
    low = None if s>sqrt(8) else (0 if s<=2 else (1-s*sqrt(max(0.,8-s*s))/4)/2)
    return dict(S=s,core=v,break_even=v/2,low=low)


def limits(n,k,m):
    p = critical(n,k,m)
    return dict(prob=str(p),**region(float(8*(p-PENALTY)-4)))
