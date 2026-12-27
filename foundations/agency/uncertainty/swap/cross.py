"""Classical two-by-two crossover. Inputs and paths cost four readings per block."""
from fractions import Fraction as F
from itertools import product
from math import lcm


def pair(v, retain, error):
    """Two reads of one carrier. Mode renewal and readout errors are independent."""
    p = error+(1-2*error)*v
    cov = retain*(1-2*error)**2*(v-F(1,2))*(1-v)
    return {(i,j): (p if i else 1-p)*(p if j else 1-p)+(cov if i==j else -cov)
            for i,j in product(range(2),repeat=2)}


def word(j, crossed):
    return {t:j[t[0],t[2+crossed]]*j[t[1],t[3-crossed]]
            for t in product(range(2),repeat=4)}


def score(record):
    a,b,c,d = record
    return (a-b)*(d-c)


def steps(j):
    return 2*j[0,0]*j[1,1], 2*j[1,0]*j[0,1]


def errors(a,b):
    """Exact (twice error numerator, common denominator) from zero blocks on."""
    den = lcm(a.denominator,b.denominator)
    u,v = int(den*a),int(den*b)
    w = den-u-v
    tie,previous = 1,0
    twice,scale,n = 1,1,0
    while True:
        yield twice,scale
        twice = twice*den-(u-v)*tie
        scale *= den
        num = (2*n+1)*w*tie-n*(w*w-4*u*v)*previous
        previous = tie
        tie,rem = divmod(num,n+1)
        if rem:
            raise ArithmeticError("nonintegral return count")
        n += 1


def deadline(a,b):
    if not 0<=b<=a or a+b>1:
        raise ValueError("oriented probabilities required")
    if a==b:
        return None
    for n,(x,y) in enumerate(errors(a,b)):
        if 50*x<=y:
            return dict(blocks=n, before=last, at=x/(2*y))
        last = x/(2*y)
