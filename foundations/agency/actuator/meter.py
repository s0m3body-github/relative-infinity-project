"""Inference on two unsigned margins. An independent recursion uses four hypotheses."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb

LEVELS = (2,4,6,7,8)
SIGNS = ((1,1),(1,-1),(-1,1),(-1,-1))


@lru_cache(None)
def live(j,d):
    return (8+j)**d+(8-j)**d


@lru_cache(None)
def correct(j,x,y):
    # The posterior denominator is live(j,x)*live(j,y).
    return (8+j)**(x+y)+(8-j)**(x+y)


@lru_cache(None)
def split(i,j,r):
    # Multiply the next unnormalized value by these factors. Retain silence.
    values = [(16*(8-r),i)] if r<8 else []
    if i==0:
        values.append((2*r,1))
    else:
        values.append((r,i+1))
        if j<8:
            values.append((r*(64-j*j),i-1))
    return tuple(values)


@lru_cache(None)
def counts(j,n):
    # Probability of each unsigned margin is m / (2 * 16**n).
    values = []
    for k in range(n//2+1):
        d = n-2*k
        weight = comb(n,k)*(64-j*j)**k*(1 if d==0 else 2)
        if weight:
            values.append((d,weight*live(j,d)))
    return tuple(values)


def variation(j,n):
    return F(sum(comb(n,k)*abs((8+j)**k*(8-j)**(n-k)-(8-j)**k*(8+j)**(n-k))
                 for k in range(n+1)),2*16**n)


@lru_cache(None)
def accuracy(j,x,y):
    q = (1+variation(j,x)*variation(j,y))/2
    mass = sum(F(u*v*correct(j,i,h),live(j,i)*live(j,h))
               for i,u in counts(j,x) for h,v in counts(j,y))
    if q!=mass/(4*16**(x+y)):
        raise ArithmeticError("independent TV")
    return q


@lru_cache(None)
def ahead(j,r,x,y):
    def probability(n,i):
        return comb(n,i)*F(r,8)**i*F(8-r,8)**(n-i)
    return sum(probability(x,i)*probability(y,k)*accuracy(j,i,k)
               for i in range(x+1) for k in range(y+1))


@lru_cache(None)
def aware(j,r,n,x,y):
    if not n:
        return accuracy(j,x,y)
    idle = F(8-r,8)*aware(j,r,n-1,x,y)
    return idle+F(r,8)*max(aware(j,r,n-1,x+1,y),aware(j,r,n-1,x,y+1))


@lru_cache(None)
def use(j,r,n,i,h,kind):
    if not n:
        return correct(j,i,h)
    values = [sum(m*use(j,r,n-1,d,y,kind) for m,d in split(x,j,r))
              for x,y in ((i,h),(h,i))]
    if kind=="best":
        return max(values)
    return values[int((i>h) if kind=="low" else (i<h))]


@lru_cache(None)
def raw(j,r,n,masses):
    # Separate Bellman calculation on the four (C, CA) hypotheses.
    if not n:
        a,b,c,d = masses
        return max(a+d,b+c)
    trials = []
    for side in (0,1):
        trial = 16*(8-r)*raw(j,r,n-1,masses) if r<8 else 0
        for sign in (-1,1):
            weights = tuple(m*(8+j*sign*u[side]) for m,u in zip(masses,SIGNS))
            trial += r*raw(j,r,n-1,weights)
        trials.append(trial)
    return max(trials)


def free(n,j,r):
    best,count = max((ahead(j,r,x,n-x),x) for x in range(n+1))
    available = aware(j,r,n,0,0)
    den = 4*128**n
    active,low,high = [F(use(j,r,n,0,0,k),den) for k in ("best","low","high")]
    if (active!=F(raw(j,r,n,(1,1,1,1)),den) or not active>=available>=best>=F(1,2)
            or active<max(low,high)):
        raise ArithmeticError("causal order")
    return dict(signed=active,available=available,fixed=best,input_slots=count,least=low,
                most=high,one_side=F(1,2),erased=F(1,2))
