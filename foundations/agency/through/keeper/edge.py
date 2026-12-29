"""When earlier reports can change the best action and when they only change odds."""
from fractions import Fraction as F
from itertools import product
from math import log2
from .bit import verify


def threshold(v):
    return (1+v*v)/2


def first(v,c):
    """First strict change after a prefix of identical reports. Positive persistence."""
    if not 0<v<1 or c<=threshold(v):
        return None
    b,mass = F(0),F(1)
    for k in range(1,2049):
        mass *= (1+v*c*b)/2
        b = (c*b+v)/(1+c*v*b)
        if c*b>v:
            return k+1,mass*(c*b-v),mass
    raise ArithmeticError("threshold search depth")


def fixed(v,n):
    t = (1-v*v)/4
    return v*(1-t**((n+1)//2))/(1-t)


def biased(v,n):
    """Balanced and tilted terminal loss, by the last-step monotone gate recursion."""
    p,q = (1+v)/2,(1-v)/2
    d,u = F(0),F(0)
    for _ in range(n):
        d,u = max(v,d,v+u),max(F(0),u,p*q*d)
    return d,u


def witness(v,n):
    # Load a hint, then alternate AND with OR. A trailing hold for even deadlines.
    word = "a"+"8e"*((n-1)//2)+("c" if n%2==0 else "")
    return verify(v,1,word)


def entropy(p):
    return -sum(t*log2(t) for t in (p,1-p) if t)


def correlated(v,c,h,n):
    """Unrestricted inference. Enumerate hint histories for two separate sign chains.

    Noise keeps its previous sign with probability h, otherwise draws at mean v.
    The latest hint and current mask specify the current noise sign exactly.
    """
    a,b,p,q,j,k = (v.numerator,v.denominator,c.numerator,c.denominator,
                   h.numerator,h.denominator)
    # Rows are masses for hidden sign + then -, followed by last hint.
    rows = [(b+a*z,b-a*z,z) for z in (1,-1)]
    weights = {(m,r,z,t):(q+p*m*r)*((k-j)*(b+a*r*t)+2*b*j*int(m*z==r*t))
               for m,r,z,t in product((1,-1),repeat=4)}
    for _ in range(n-1):
        fresh = []
        for u,w,z in rows:
            for t in (1,-1):
                fresh.append((u*weights[1,1,z,t]+w*weights[-1,1,z,t],
                              u*weights[1,-1,z,t]+w*weights[-1,-1,z,t],t))
        rows = fresh
    total = sum(u+w for u,w,_ in rows)
    d = F(sum(abs(u-w) for u,w,_ in rows),total)
    risk = sum((u+w)/total*entropy(u/(u+w)) for u,w,_ in rows if u+w)
    return d,entropy(float((1+v)/2))-risk
