"""Clocked three-state sign test and untimed saturating counters."""
from fractions import Fraction as F
from itertools import product
from .pointer import angle,expected

SIGNS = (-1,1)


def block(s,z,i,k):
    # 0 all plus so far, 1 spoiled, 2 permanently accepted.
    if s==2:
        return 2
    spoiled = s==1 or z<0
    if i%k==0:
        return 0 if spoiled else 2
    return int(spoiled)


def closed(v,blocks,k):
    p,q = (1+v)/2,(1-v)/2
    return (1-q**k)**blocks-(1-p**k)**blocks


def correspondence(v,c,n):
    return expected(float(v),float(c),n,angle(n,float(v)))


def execute(v,c,n,size,transition,initial):
    """Integer forward probability table. A clock can address a transition only."""
    row = [[int(s==initial) for s in range(size)] for m in SIGNS]
    for i in range(1,n+1):
        fresh = [[0]*size for m in SIGNS]
        for j,h in enumerate(SIGNS):
            for m,(s,z) in product(SIGNS,product(range(size),SIGNS)):
                move = c.denominator+c.numerator*m*h
                read = v.denominator+v.numerator*m*z
                fresh[int(m>0)][transition(s,z,i)] += row[j][s]*move*read
        row = fresh
    return row


def machine(v,c,n,k,polarity=1):
    row = execute(v,c,n,3,lambda s,z,i:block(s,polarity*z,i,k),0)
    return F(polarity*(row[1][2]-row[0][2]),sum(row[1]))


def counter(v,c,n,size):
    row = execute(v,c,n,size,lambda s,z,i:min(size-1,max(0,s+z)),(size-1)//2)
    return F(sum(abs(a-b) for a,b in zip(*row)),2*sum(row[1]))


def run_boundary(v,n,k):
    # Alternate forward recursion on all hint prefixes for static mask.
    a,b = v.numerator,v.denominator
    total = 0
    for m in SIGNS:
        stack = [(0,1,0)]
        while stack:
            i,prob,state = stack.pop()
            if i==n:
                total += m*prob*(state==2)
            else:
                for z in SIGNS:
                    stack.append((i+1,prob*(b+a*m*z),block(state,z,i+1,k)))
    return F(total,(2*b)**n)
