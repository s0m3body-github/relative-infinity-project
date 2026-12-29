"""Increase the comparison depth on the unresolved grid using integer transitions."""
from fractions import Fraction as F
from math import lcm
from .body import table
from .channel import tv
from .reserve import dispatch,rest
from .uniform import ALL


def continuation(i):
    eta = F(i,4000000)
    edges = [(j,ALL.index(s),q) for j,z in enumerate(ALL) for s,q in rest(z,eta).items()]
    den = lcm(*(p.denominator for _,_,p in edges))
    weights = [(a,b,int(p*den)) for a,b,p in edges]
    idle,active,joint = dispatch((8,8),2,True)
    loss = [idle.get(s,F(0))-active.get(s,F(0)) for s in ALL]
    gain = [tv(2)*joint.get(s,F(0)) for s in ALL]
    b,u = zip(*[(x,y-x) for x,y in map(table,ALL)])
    scale = lcm(*(a.denominator for v in (loss,gain,b,u) for a in v))
    x,y,b,u = ([int(z*scale) for z in v] for v in (loss,gain,b,u))

    def advance(vec,column):
        out = [0]*len(ALL)
        for a,b,p in weights:
            if column:
                out[a] += vec[b]*p
            else:
                out[b] += vec[a]*p
        return out

    def dot(l,r):
        return sum(a*b for a,b in zip(l,r))

    j = 32
    check = {}
    wins = []
    for n in range(225):
        net = dot(y,u)-dot(x,b)
        if net>=0:
            wins.append(n)
        if n in (1,39,40,41,96,129):
            check[n] = F(net,scale**2*den**n)
        if n==j:
            if any(w and not v for w,v in zip(u,b)):
                raise ArithmeticError("unsupported benefit")
            cap = max(F(w,v) for w,v in zip(u,b) if v)
            if not all(b[ALL.index(s)] for s in ((6,4),(4,6))):
                raise ArithmeticError("missing continuation")
        b,u = advance(b,True),advance(u,True)
    after = None
    for k in range(193):
        test = [v*cap.denominator-w*cap.numerator for v,w in zip(x,y)]
        if min(test)>=0 and test[ALL.index((4,6))]>0:
            after = k+j
            break
        x,y = advance(x,False),advance(y,False)
    return dict(after=after,nonnegative=wins,check=check)
