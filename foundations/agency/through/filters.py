"""Finite votes with calibrated marginal laws. All constructions use integers."""
from fractions import Fraction
from math import comb, lcm


def endpoints(n,m,d,b):
    return (Fraction(int(d==m),b**m), Fraction(comb(n,d),comb(m,d)*b**d))


def mass(n,m,d,b,upper):
    """Integer histogram of wrong votes. Invert descending factorial moments."""
    prob = endpoints(n,m,d,b)[int(upper)]
    total = lcm(prob.denominator, b**d)
    hist = [0]*(n+1)
    if upper or d==m:
        high = m if upper else n
        hist[high] = total*prob.numerator//prob.denominator
    for k in reversed(range(d+1)):
        used = sum(comb(j,k)*hist[j] for j in range(k+1,n+1))
        hist[k] = comb(n,k)*(total//b**k)-used
    return hist


def check(n,m,d,b):
    """Certify marginals by conditioning on how many of a fixed d-set fail."""
    for upper in (False,True):
        hist = mass(n,m,d,b,upper)
        total = sum(hist)
        if min(hist)<0 or total<=0:
            raise ArithmeticError((n,m,d,b,upper))
        for r in range(d+1):
            # Count d-subsets with r faults by drawing from the whole population.
            actual = sum(w*comb(k,r)*comb(n-k,d-r) for k,w in enumerate(hist) if w)
            expected = total*comb(n,d)*comb(d,r)*(b-1)**(d-r)
            if actual*b**d != expected:
                raise ArithmeticError("pattern")
        if Fraction(sum(hist[m:]),total)!=endpoints(n,m,d,b)[int(upper)]:
            raise ArithmeticError("tail")
    return endpoints(n,m,d,b)


def masks_check(n,m,d,b,upper):
    """Expand actual strings and sum over all supersets of each inspected mask."""
    hist = mass(n,m,d,b,upper)
    unit = lcm(*(comb(n,k) for k in range(n+1)))
    cells = [hist[k]*(unit//comb(n,k)) for k in range(n+1)]
    words = [cells[s.bit_count()] for s in range(1<<n)]
    for bit in range(n):
        pos = 1<<bit
        for s in range(1<<n):
            if not s & pos:
                words[s] += words[s|pos]
    seen = 0
    for s, weight in enumerate(words):
        if s.bit_count() <= d:
            seen += 1
            if weight*b**s.bit_count()!=words[0]:
                raise ArithmeticError("raw subset")
    return seen
