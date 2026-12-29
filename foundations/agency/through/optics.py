"""How much discriminative input could be reaching a response?"""
from fractions import Fraction as F


def certificates(p):
    # Constant 0, constant 1, match, reverse.
    if not 0 <= p <= 1:
        raise ValueError(p)
    c = min(p,1-p)
    return (c,c,p-c,1-p-c), (0,0,p,1-p)


def measure(weights):
    if min(weights)<0 or sum(weights)!=1:
        raise ValueError("invalid mixture")
    programs = ((0,0),(1,1),(0,1),(1,0))
    return tuple(sum((w for z,w in zip(programs,weights,strict=True) if criterion(z)),F(0))
                 for criterion in (lambda z:z[0]==0,lambda z:z[1]==1,lambda z:z[0]!=z[1]))
