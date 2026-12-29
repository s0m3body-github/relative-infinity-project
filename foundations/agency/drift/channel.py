"""Eight worlds, local returns and unobserved one-tick evolution. Use integer weights."""
from itertools import product
from math import gcd

WORLDS = tuple(product((-1,1),repeat=3))
A,C,H = zip(*WORLDS)
O = tuple(a*c for a,c,h in WORLDS)
D = 128**2*256


def prior(h=0):
    return tuple(int(h==0 or h==s) for s in H)


def margin(w,sign=A):
    return sum(m*f for m,f in zip(w,sign))


def observe(w,side,mark,c,r):
    # The sign is normalized by the locally issued command.
    if not mark:
        return tuple(v*16*(8-r) for v in w)
    return tuple(v*r*(8+c*mark*f) for v,f in zip(w,C if side=="I" else O))


def move(w,a,g):
    # Independent multipliers with means a/8 and H*g/8. Preserve H.
    u = tuple(v*(8+a)+w[i^4]*(8-a) for i,v in enumerate(w))
    return tuple(v*(8+g*H[i])+u[i^2]*(8-g*H[i]) for i,v in enumerate(u))


def branch(w,action,a,g,c,r):
    """Project the observed pair, using zero also on an unused channel. Scale D."""
    taps = (1,-1,0) if r<8 else (1,-1)
    for x in taps if action in ("I","B") else (0,):
        u = observe(w,"I",x,c,r) if action in ("I","B") else tuple(128*v for v in w)
        for y in taps if action in ("O","B") else (0,):
            v = observe(u,"O",y,c,r) if action in ("O","B") else tuple(128*m for m in u)
            if any(v):
                yield (x,y),move(v,a,g)


def process(*args):
    return dict(branch(*args))


def reduce(w):
    # Divide a common mass. Do not lose the likelihood of reaching this history.
    f = gcd(*w)
    return f,tuple(v//f for v in w)


def canonical(w):
    # Relabel A or C and the corresponding observable signs. Relabeling H
    # additionally reverses both future returns on every other tick.
    return min(tuple(w[i^j] for i in range(8)) for j in range(8))
