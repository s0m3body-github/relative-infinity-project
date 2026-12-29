"""Exact pathwise comparison with a compensated source flip and a sealed audit."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from math import comb,lcm
from .wire import act

SGN = (-1,1)


def allowed(v,k):
    return abs(v+k)/2,1-abs(v-k)/2


def couple(v,k,match):
    # Both signs have the required individual laws. No setting is used here.
    both = (2*match+v+k)/4
    a,b = (1+v)/2,(1+k)/2
    table = {(1,1):both,(1,-1):a-both,(-1,1):b-both,(-1,-1):1-a-b+both}
    if min(table.values())<0 or sum(table.values())!=1:
        raise ArithmeticError("infeasible")
    return table


def tv(a,b):
    return F(sum(abs(a[x]-b[x]) for x in set(a)|set(b)),2*sum(a.values()))


def visit(s,t,m):
    r,done = act(int(s<0),int(t<0),m)
    if done!=1:
        raise ValueError("unfinished")
    return 1-2*r


def compare(v,k):
    """Condition on arbitrary settings. The remote signs below are adjusted by xy."""
    lo,hi = allowed(v,k)
    mid = (1+v*k)/2
    levels = (lo,(lo+mid)/2,mid,(mid+hi)/2,hi)
    models = [couple(v,k,w) for w in levels]
    scale = lcm(*(w.denominator for law in models for w in law.values()))
    flags = set()
    prior = None
    d = F(0)
    scores = []
    actual = []
    for law,target in zip(models,levels):
        # Exposed records include even the first unmasked sign as an adverse check.
        early,late,mask,source = (Counter() for _ in range(4))
        hit = signed = total = 0
        for e,f in product(SGN,repeat=2):
            weight = int(law[e,f]*scale)
            for a,h,u,g in product(SGN,repeat=4):
                # AC=e. New source has base parity g at contrast 7/10.
                w = weight*(10+7*g)
                c,remote = a*e,u*g
                emitted = f*u
                for j,l,r,t in product(SGN,repeat=4):
                    # Only these two visible calibration outcomes reach the latch.
                    first = visit(a,j,h)
                    other = visit(c,l,1)
                    latch = first*other*j*l
                    final = visit(emitted,r,h*f*latch)
                    second = visit(remote,t,1)
                    record = j,l,r,t,first,other,final,second,latch
                    early[record,a] += w
                    late[record,emitted] += w
                    mask[h,h*f] += w
                    source[emitted,remote] += w
                    signed += w*final*second*r*t
                    hit += w*int(final*r==emitted)
                    total += w
        if prior is None:
            prior = early,late,mask,source
        if (early!=prior[0] or mask!=prior[2] or source!=prior[3]):
            flags.add("distinguishable")
        d = tv(late,prior[1])
        if d!=target-lo or F(hit,total)!=target or F(signed,total)!=v*F(7,10):
            flags.add("certificate")
        actual.append(str(F(hit,total)))
        scores.append(str(F(4*signed,total)))
    return dict(flags=sorted(flags),v=str(v),k=str(k),scores=scores,accuracy=actual,
                separation=str(d),unmasked=str(4*F(7,10)*k),settings="aligned" if v>F(7,10)
                else "random",paths=5*4*16*16)


def tail(n,k,p):
    a,b = p.numerator,p.denominator
    return F(sum(comb(n,i)*a**i*(b-a)**(n-i) for i in range(k,n+1)),b**n)


def prices(low,high):
    """First fixed-size deterministic upper-tail test at 5% size and 90% power."""
    if not 0<=low<high<=1:
        raise ValueError("ordered alternatives")
    k = 1
    for n in range(1,1025):
        while tail(n,k,low)>F(1,20):
            k += 1
        power = tail(n,k,high)
        if power>=F(9,10):
            return n,k,float(tail(n,k,low)),float(power)
    raise ArithmeticError("grid exhausted")
