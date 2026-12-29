"""How much can a receiver learn by forecasting its own next input reading?"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, lcm

from .channel import PAIR, SIGNS, likelihood, printed


def sample(v,mode):
    # Three possible retained outcomes per fully observed block.
    p = [F(0)]*3
    for x,y,z in product(SIGNS,repeat=3):
        group = {"ends":int(x!=z),
                 "triple":2 if x!=z else int(x!=y),
                 "score":2 if x!=y else int(y!=z)}[mode]
        p[group] += printed(v,(0,1,2),(x,y,z))
    return p


def counts(n,mode,r):
    # Gate: at most one absolute sign in scratch, plus agreement and a counter.
    # An incomplete block is ignored. For the likelihood comparison its erasure
    # must remain distinguishable from disagreement in a completed triple.
    p,q = (sample(v,mode) for v in PAIR)
    t = r**(2 if mode=="ends" else 3)
    if mode=="triple" and t<1:
        return sum(comb(n,j)*t**j*(1-t)**(n-j)*counts(j,mode,F(1))[0]
                   for j in range(n+1)),None
    p,q = ([t*x,t*y,1-t+t*z] for x,y,z in (p,q))
    den = lcm(*(x.denominator for x in p+q))

    def powers(probs):
        return [[int(h*den)**i for i in range(n+1)] for h in probs]

    (u,v,w),(a,b,c) = powers(p),powers(q)
    totals,buys = [0,0],[0,0]
    change = 0
    for i in range(n+1):
        m = comb(n,i)
        mult = 1
        for j in range(n-i+1):
            k = n-i-j
            left = m*mult*u[i]*v[j]*w[k]
            right = m*mult*a[i]*b[j]*c[k]
            totals[0] += left
            totals[1] += right
            change += max(0,right-left)
            if (2*i>5*j if mode=="score" else right>left):
                buys[0] += left
                buys[1] += right
            mult = mult*k//(j+1)
    if totals!=[den**n]*2:
        raise ArithmeticError("lost histories")
    return F(change,den**n),[F(buy,den**n) for buy in buys]


def trial(n,r):
    ends = counts(n,"ends",r)[0]
    triple = counts(n,"triple",r)[0]
    compressed,(fast,slow) = counts(n,"score",r)
    gate = slow-fast
    if not 0<=gate<=compressed<=triple<=1:
        raise ArithmeticError("unauthorized reading")
    return dict(ends=ends,triple=triple,compressed=compressed,fast=fast,slow=slow,
                gain=gate/640,best=triple/640,donor=0)


def stream(n):
    # Consecutive live inputs, no reinitialisation. Erase every sign after
    # forming disjoint adjacent pairs or disjoint first-to-third products.
    mass = {key:defaultdict(F) for key in ("full","adjacent","delay")}
    for x in product(SIGNS,repeat=n):
        a,b = (likelihood(v,range(n),x)[0] for v in PAIR)
        mass["full"][x] += b-a
        for step,key in ((2,"adjacent"),(3,"delay")):
            rel = tuple(x[i]*x[i+step-1] for i in range(0,n-step+1,step))
            mass[key][rel] += b-a
    distance = {k:sum(map(abs,rows.values()))/2 for k,rows in mass.items()}
    if distance["adjacent"] or distance["delay"]!=counts(n//3,"ends",F(1))[0]:
        raise ArithmeticError("wrong pairing")
    return distance
