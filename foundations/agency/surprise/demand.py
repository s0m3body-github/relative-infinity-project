"""Plan in the plane of expected live returns and usable polarity evidence."""
from collections import Counter
from fractions import Fraction as F
from math import gcd

from ..lifetime.forward import visible
from ..lifetime.cell import D, COMMANDS
from ..lifetime.mark import RULES

ZERO = ((0,0),)


def envelope(candidates):
    """Undominated exposed points, walking from most life to most evidence."""
    points = []
    for z in sorted(set(candidates),reverse=True):
        if points and z[1]<=points[-1][1]:
            continue
        while len(points)>=2:
            x,y = points[-2:]
            if (x[0]-y[0])*(z[1]-y[1]) < (y[0]-z[0])*(y[1]-x[1]):
                break
            points.pop()
        if points and sum(z)<=sum(points[-1]):
            continue
        points.append(z)
    return tuple(points)


def choose(fronts):
    return envelope(p for front in fronts for p in front)


def plus(fronts):
    """Add independent record-contingent plans by merging their edge directions."""
    a = b = 0
    steps = Counter()
    for front in fronts:
        a += front[0][0]
        b += front[0][1]
        for (u,v),(x,y) in zip(front,front[1:]):
            steps[F(u-x,y-v)] += y-v
    out = [(a,b)]
    for angle,width in sorted(steps.items()):
        a -= angle.numerator*(width//angle.denominator)
        b += width
        out.append((a,b))
    return tuple(out)


def value(front,r):
    return max(a+b*r for a,b in front)


def pay(front,h,r):
    return F(value(front,r),4*h*D**h)


def crossings(a,b):
    """Check all segments of the two convex graphs, including possible ties."""
    knots = {F(0),F(1)}
    for poly in (a,b):
        knots.update(F(x-u,v-y) for (x,y),(u,v) in zip(poly,poly[1:]))
    gap = [(r,value(a,r)-value(b,r)) for r in sorted(knots)]
    roots = {r for r,g in gap if g==0}
    for (r,g),(s,h) in zip(gap,gap[1:]):
        if g*h<0:
            roots.add((h*r-g*s)/(h-g))
    return sorted(roots)


class Plans:
    """No hidden K reaches an action. Labels are symmetric at future decisions."""

    def __init__(self,q):
        self.q = q
        self.cache = {}
        self.rows = {}

    def transition(self,e,m,op):
        key = (e,m,op)
        if key not in self.rows:
            a,b = [visible(6,e,m,k,self.q,op) for k in (0,1)]
            self.rows[key] = [(x,y,a.get((x,y),0),b.get((x,y),0))
                              for x,y in a.keys()|b.keys()]
        return self.rows[key]

    def contribute(self,h,events,bonus=0):
        """One unit of call mass now, and one at each remaining time."""
        life,info = 0,bonus
        terms = []
        for e,m,x,y in events:
            if x+y==0:
                continue
            life += x+y
            info += abs(x-y)
            if h>1:
                g = gcd(x,y)
                small,large = sorted((x//g,y//g))
                key = (e,m,small,large,h-1)
                if key not in self.cache:
                    self.cache[key] = choose(self.both(*key))
                terms.append(tuple((g*a,g*b) for a,b in self.cache[key]))
        scale = D**(h-1)
        terms.append(((scale*life,scale*info),))
        return plus(terms)

    def both(self,e,m,i,j,h):
        def actions(r,f,l):
            return choose(self.contribute(h,((x,y,i*a,j*b) for x,y,a,b in
                          self.transition(e,m,(r,f,l,c)))) for c in COMMANDS)
        skip = actions(-1,0,0)
        test = plus(choose(plus(actions(r,f,l) for l in (0,1))
                           for f in (0,1)) for r in (0,1))
        return skip,test

    def close(self,rules,read):
        """Average hidden seeds and origins before the answer and continuation."""
        slots = Counter()
        full = 0
        for bit,rule in enumerate(rules):
            for op in rule:
                r,_,l,_ = op
                label = {"old":0,"bit":l,"write":bit^l,"select":bit}[read]
                for e,m,x,y in self.transition(3,8,op):
                    # Only directed commands use a random seed here, so both
                    # counts contain the unused fair passive coin.
                    if x%len(rules) or y%len(rules):
                        raise ArithmeticError("seed multiplicity")
                    x,y = x//len(rules),y//len(rules)
                    slots[e,m,label,0] += x
                    slots[e,m,label,1] += y
                    full += abs(x-y)
        events = tuple(sorted((e,m,slots[e,m,z,0],slots[e,m,z,1])
                       for e,m,z in {u[:3] for u in slots}))
        return events,full-sum(abs(x-y) for _,_,x,y in events)

    def contracts(self,h):
        skip,test = self.both(3,8,1,1,h)
        def scheme(seed,select):
            return tuple((r,1,l,r^seed^(l*select)) for r in (0,1) for l in (0,1))
        paid = set(self.close([rule],"old") for rule in RULES[3:])
        out = dict(skip=skip,full=test,
                   old=choose(self.contribute(h,events) for events,_ in paid),
                   later=choose(self.contribute(h,events,bonus) for events,bonus in paid))
        for name in ("bit","select","write"):
            rules = [scheme(i,name=="select") for i in range(1 if name=="bit" else 2)]
            out[name] = self.contribute(h,self.close(rules,name)[0])
        return out
