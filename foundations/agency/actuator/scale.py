"""Exact fixed schedule optimum and a conservative time certificate for feedback."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb

TARGET = F(4,5)  # posterior advantage over one half, doubled


@lru_cache(None)
def odd(j,d):
    if not d:
        return F(j,8)
    return odd(j,d-1)+F(j,8)*comb(2*d,d)*F(64-j*j,256)**d


def fixed(j,k,n):
    if n<k:
        return F(0)
    d,more = divmod((n-k)//2,k)
    return odd(j,d)**(k-more)*odd(j,d+1)**more


def tail(j,n,level):
    # A true-direction walk past K*h guarantees all K two-sided exits.
    excess = n*j-8*level
    return F(excess**2,excess**2+n*(64-j*j)) if excess>0 else F(0)


def first(test):
    lo,hi = 0,1
    while not test(hi):
        lo,hi = hi,hi*2
    while hi>lo+1:
        mid = (hi+lo)//2
        if test(mid):
            hi = mid
        else:
            lo = mid
    return hi


def compare(j,k):
    fixed_n = first(lambda n:fixed(j,k,n)>=TARGET)
    if not fixed(j,k,fixed_n-1)<TARGET<=fixed(j,k,fixed_n):
        raise ArithmeticError("unbracketed")
    h = 1
    best = None
    while best is None or k*h*8<best[0]*j:
        high,low = (8+j)**h,(8-j)**h
        bias = F(high-low,high+low)**k
        if bias>TARGET:
            limit = TARGET/bias
            n = first(lambda n:tail(j,n,k*h)>=limit)
            candidate = n,h,bias*tail(j,n,k*h)
            if best is None or n<best[0]:
                best = candidate
        h += 1
    n,h,guarantee = best
    if guarantee<TARGET:
        raise ArithmeticError("tail")
    return dict(fixed=fixed_n,sufficient=n,threshold=h,saving=fixed_n-n,
                lower_ppb=(1+guarantee)*500000000//1,
                fixed_at_deadline_ppb=(1+fixed(j,k,n))*500000000//1)
