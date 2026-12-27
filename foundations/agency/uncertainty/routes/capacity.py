"""Private preparation volume for a causal comparison. All costs are exact."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb


def risk(m,b,t):
    n = min(b,max(0,t-m))
    return F(sum(comb(n,k) for k in range(min(m,n+1))),1<<n)


def volume(b,r):
    return sum(comb(b,k) for k in range(min(b,r)+1))


def envelope(n,r):
    """Piecewise linear through powers of two, in units of initial states."""
    if n==0 or r<0:
        return F(0)
    b = n.bit_length()-1
    return volume(b,r)+F(n-(1<<b),1<<b)*volume(b,r-1)


@lru_cache(maxsize=None)
def split(n,r):
    """Unlimited-depth minimax prediction on a binary tree with n leaves."""
    if r<0 or n==0:
        return 0
    if n==1:
        return 1
    return min(max(split(x,r)+split(n-x,r-1),split(x,r-1)+split(n-x,r))
               for x in range(1,n//2+1))


@lru_cache(maxsize=None)
def game(n, state, t):
    """Independent finite game. State counts unseen signs for each address.

    Optimize every assignment of remaining private preparations to public
    addresses and hidden settings. The early supplier sees the address before
    choosing its bit. Afterward the sign and switch are public.
    """
    if n==0 or not sum(state):
        return 0
    if t<sum(state) or n==1:
        return n
    # Allocate the n equiprobable preparations over public port choices.
    best = [0]+[n+1]*n
    for i,missing in enumerate(state):
        def change(lost):
            key = list(state)
            key[i] = lost
            return tuple(sorted(key))
        # For an unseen port either sign sets its reference. On a
        # surviving port one reply eliminates it and one leaves it alive.
        left = change(min(1,missing))
        right = change(max(0,missing-1))
        a = [game(x,left,t-1) for x in range(n+1)]
        b = [game(x,right,t-1) for x in range(n+1)]
        per = [min(max(a[x]+b[y-x],b[x]+a[y-x]) for x in range(y//2+1))
               for y in range(n+1)]
        best = [min(best[k-j]+per[j] for j in range(k+1)) for k in range(n+1)]
    return best[n]


class Meter:
    """A public reference on a new port, one private setting per follow-up."""
    def __init__(self,m,b):
        self.m = m
        self.left = b
        self.port = 0
        self.first = None

    @property
    def draw(self):
        return self.first is not None and self.left>0

    def observe(self,sign):
        if self.draw:
            self.left -= 1
        if self.first is None:
            self.first = sign
        elif self.first!=sign:
            self.port += 1
            self.first = None
