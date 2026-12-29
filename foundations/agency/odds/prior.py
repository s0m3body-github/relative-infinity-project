"""Physical marks, prevalence limits, and prior-independent decision rules."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb

from ..receipts.use import replay, training
from ..receipts.bridge import STATION, H

ONE = F(1)
BLIND = F(3,4)
KEEPS = (F(0), F(1,8), F(1,4), H, ONE)


def gates():
    """Two decisions on the high-energy branch of 241200."""
    a,b,_ = replay((6,2),1,H,False,"keep")
    c,d,_ = replay((6,2),1,H,False,("keep","send"))
    return a-c,d-b


def marks(loss):
    r = STATION if loss else ONE
    return [(1-r,1-r)]+[(r*x,r*y) for _,x,y in training(H)]


def histories(n, loss):
    """Integer masses by received positives and negatives. Silence is implicit."""
    weights = [(int(128*x), int(128*y)) for x,y in marks(loss)]
    rows = {}
    for u in range(n+1):
        for v in range(n-u+1) if loss else (n-u,):
            z = n-u-v
            ways = comb(n,u)*comb(n-u,v)
            rows[u,v] = tuple(ways*weights[0][i]**z*weights[1][i]**v*weights[2][i]**u
                              for i in range(2))
    total = 128**n
    if tuple(map(sum,zip(*rows.values()))) != (total,total):
        raise ArithmeticError("population")
    return rows,total


def rule(rows,total):
    """At each possible cut, exchange false alarms against missed opportunities."""
    x = y = 0
    for i,j in sorted(rows.values(),key=lambda z:F(z[1],z[0]),reverse=True):
        if 3*(x+i)+y+j >= total:
            coin = F(total-3*x-y, 3*i+j)
            return (x+coin*i)/total, (y+coin*j)/total, F(j,i), coin
        x,y = x+i,y+j
    raise ArithmeticError("threshold")


def conservative(loss):
    # On a positive mark only. Arrange the blind frequency at the indifference point.
    a,b = marks(loss)[2]
    return a/(a+3*b), b/(a+3*b)


def expected(a,b,w,keep):
    """Explicit joint law of training type, deployment type and pilot activation."""
    total = F(0)
    for old,new in product((0,1), repeat=2):
        mass = (w if old else 1-w)*(keep*(old == new)+(1-keep)*(w if new else 1-w))
        prob = b if old else a
        total += mass*(1-prob if new else 3*prob)
    return total


def worst(a,b,keep):
    k = 4*(1-keep)*(b-a)
    probes = [F(0),ONE]
    if k > 0:
        q = (1-b-3*a+k)/(2*k)
        if 0 < q < 1:
            probes.append(q)
    return max((expected(a,b,w,keep),w) for w in probes)


def risk_floor(rows,total):
    # Lower bound from endpoint/midpoint weights 1:2:1. Round each bin down.
    scale = 2**80
    low = sum((x*y*scale)//(8*total*(x+y)) for x,y in rows.values())
    return F(1,16)+F(low,scale), F(1,16)+F(low+len(rows),scale)


def check(n, loss):
    rows,total = histories(n,loss)
    a,b,cut,mix = rule(rows,total)
    flags = []
    # Reconstruct the controller from the stored histogram and verify its dual bound.
    threshold = 3/(3+cut)
    picked = [F(0), F(0)]
    bayes = F(0)
    for (u,v),(x,y) in rows.items():
        lr = F(10,9)**u*F(6,7)**v
        take = mix if lr == cut else int(lr>cut)
        picked[0] += x*take
        picked[1] += y*take
        bayes += min(3*(1-threshold)*x,threshold*y)
    if picked != [a*total,b*total] or bayes != 3*a*total or 3*a != 1-b:
        flags.append("dual")
    if n <= 6:
        raw = defaultdict(lambda:[F(0),F(0)])
        data = marks(loss)
        for word in product(range(3),repeat=n):
            for i in range(2):
                v = ONE
                for m in word:
                    v *= data[m][i]
                if v:
                    raw[word.count(2),word.count(1)][i] += v
        if {k:tuple(t*total for t in s) for k,s in raw.items()} != rows:
            flags.append("raw")
    for keep in KEEPS:
        if worst(a,b,keep)[0] != BLIND+(F(1,4)-keep)*(b-a):
            flags.append("switch")
    x,y = conservative(loss) if n else (F(1,4),F(1,4))
    if worst(x,y,F(0))[0] != BLIND or (n and worst(x,y,F(1,1000))[0] >= BLIND):
        flags.append("conservative")
    # Price of retaining only the latest non-silent sign. Empty history is distinguishable.
    absent = (1-STATION)**n if loss else int(not n)
    last = {i: (a*(1-absent)*total, b*(1-absent)*total)
            for i,(a,b) in enumerate(marks(False)[1:]) if absent != 1}
    if absent:
        last[2] = absent*total,absent*total
    lx,ly,_,_ = rule(last,total)
    if 3*lx < 3*a:
        flags.append("compression")
    return dict(flags=flags, bins=len(rows), act=[a,b], loss=3*a, last=3*lx,
                dual=threshold, tie=[cut,mix], advantage=b-a, lower=risk_floor(rows,total),
                separation=F(sum(abs(x-y) for x,y in rows.values()),2*total),
                conservative=[x,y], fresh=worst(a,b,F(0))[0])
