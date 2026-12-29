"""Exact two-state observers for a noisy, persistent sign. No simulated random draws."""
from fractions import Fraction as F
from itertools import product

SIGNS = (-1,1)


def ceiling(v,c):
    return v/(1-abs(c)*(1-v)/2)


def truth(g,m,z):
    return 2*((g >> (2*(m>0)+(z>0))) & 1)-1


def coefficients(g):
    return tuple(sum(truth(g,m,z)*w(m,z) for m,z in product(SIGNS,repeat=2))
                 for w in (lambda m,z:1, lambda m,z:m, lambda m,z:z, lambda m,z:m*z))


GATES = tuple(map(coefficients,range(16)))


def hull(points):
    """Integer monotone chain with a witness program attached to each vertex."""
    def turn(a,b,p):
        return (b[0]-a[0])*(p[1]-a[1])-(p[0]-a[0])*(b[1]-a[1])
    seq = sorted(points)
    out = {}
    for it in (seq,reversed(seq)):
        walk = []
        for p in it:
            while len(walk)>1 and turn(walk[-2],walk[-1],p)<=0:
                walk.pop()
            walk.append(p)
        out.update((p,points[p]) for p in walk)
    return out


def optimal(v,c,n):
    """Vertices in coordinates mean sign and correlation. Clock supplied free."""
    a,b = v.numerator,v.denominator
    p,q = c.numerator,c.denominator
    frontier = {(1,0):""}
    scale = 1
    rows = []
    for _ in range(n):
        tmp = {}
        for (u,r),word in frontier.items():
            for gate,(w,x,y,z) in enumerate(GATES):
                bias = (w*scale+x*u)*b*q+z*a*p*r
                corr = x*p*b*r+(y*scale+z*u)*a*q
                tmp.setdefault((bias,corr),word+format(gate,"x"))
        frontier = hull(tmp)
        scale *= 4*b*q
        best = max(frontier,key=lambda pt:(pt[1],pt[0]))
        rows.append((F(best[1],scale),frontier[best],len(frontier)))
    return rows


def advance(v,c,row,g):
    """A second method, evolving all four joint masses (mask, memory)."""
    new = [0]*4
    for (old,m),weight in zip(product(SIGNS,repeat=2),row):
        for h,z in product(SIGNS,repeat=2):
            move = c.denominator+old*h*c.numerator
            read = v.denominator+h*z*v.numerator
            new[2*(h>0)+(truth(g,m,z)>0)] += weight*move*read
    return new


def reward(row):
    a,b,c,d = row
    return F(a+d-b-c,sum(row))


def verify(v,c,word):
    state = [0,1,0,1]
    for g in word:
        state = advance(v,c,state,int(g,16))
    return reward(state)


def exhaustive(v,c,n):
    def rec(state,left):
        if not left:
            return reward(state)
        return max(rec(advance(v,c,state,g),left-1) for g in range(16))
    return rec([0,1,0,1],n)


def full(v,c,n):
    """All delayed report words, with arbitrary postprocessing at each prefix."""
    a,b = v.numerator,v.denominator
    p,q = c.numerator,c.denominator
    mass = [(1,1)]
    values = []
    for _ in range(n):
        fresh = []
        for plus,minus in mass:
            u = (q+p)*plus+(q-p)*minus
            w = (q-p)*plus+(q+p)*minus
            fresh.extend(((u*(b+a),w*(b-a)),(u*(b-a),w*(b+a))))
        mass = fresh
        values.append(F(sum(abs(u-w) for u,w in mass),sum(u+w for u,w in mass)))
    return values
