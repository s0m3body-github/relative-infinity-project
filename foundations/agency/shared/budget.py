"""Binary refinements and the joint score, using integer masses only."""
from fractions import Fraction as F
from math import isqrt


def joint(weights):
    n = sum(weights)
    return 2*(1-F(sum(a*a for a in weights),n*n))


def split(a,b,c,d):
    n = a+b+c+d
    u = F(4*(a+b)*(c+d),n*n)
    ordinary = u
    collision = u
    for i,j in ((a,b),(c,d)):
        if i+j:
            ordinary += F(4*i*j,n*(i+j))
            collision += F(4*i*j,n*n)
    return u,ordinary,collision


def examine(row):
    a,b,c,d = row
    va,ab,c1 = split(a,b,c,d)
    vb,ba,c2 = split(a,c,b,d)
    den = (a+b)*(c+d)*(a+c)*(b+d)
    rho2 = F((a*d-b*c)**2,den) if den else F(0)
    if ab-ba!=rho2*(va-vb):
        raise ArithmeticError("conditional variance identity")
    if c1!=c2 or c1!=joint(row):
        raise ArithmeticError("collision chain")
    return ab,ba,c1


def peak_interval():
    scale = 10**24
    def root(x):
        k = isqrt(x.numerator*scale**2//x.denominator)
        return F(k,scale),F(k+1,scale)
    a,b = root(F(13))
    lo,hi = (a-3)/2,(b-3)/2
    if not lo**2+3*lo <= 1 <= hi**2+3*hi:
        raise ArithmeticError("stationary point")
    return lo*root(1+lo)[0]*(1-2*hi),hi*root(1+hi)[1]*(1-2*lo)
