"""Exact upper envelopes over all binary priors. All points have the same divisor."""
from fractions import Fraction as F
from functools import lru_cache

from .channel import UNIT, LETTERS, actions, counts


def hull(points):
    best = {}
    for x,y in points:
        best[x] = max(y,best.get(x,-1))
    frontier = []
    top = -1
    for x,y in sorted(best.items(),reverse=True):
        if y>top:
            frontier.append((x,y))
            top = y
    out = []
    for x,y in reversed(frontier):
        while len(out)>=2:
            (a,b),(c,d) = out[-2:]
            if (d-b)*(x-c)>(y-d)*(c-a):
                break
            out.pop()
        out.append((x,y))
    return tuple(out)


def add(a,b):
    """Upper boundary of Minkowski sum, merging edges by decreasing slope."""
    i = j = 0
    out = []
    while True:
        x,y = a[i]
        u,v = b[j]
        out.append((x+u,y+v))
        if i+1==len(a):
            if j+1==len(b):
                return tuple(out)
            j += 1
        elif j+1==len(b):
            i += 1
        else:
            c,d = a[i+1]
            r,s = b[j+1]
            sign = (d-y)*(r-u)-(s-v)*(c-x)
            i += sign>=0
            j += sign<=0


def transform(path,x,y):
    # A zero likelihood collapses one axis. Keep the best endpoint on the other.
    if not x or not y:
        return ((x*path[-1][0],y*path[0][1]),)
    return tuple((x*a,y*b) for a,b in path)


def optimize(points,p):
    return max(p*x+(1-p)*y for x,y in points)


class Planner:
    def __init__(self,w,keep):
        self.keep = keep
        self.n,self.d = w.numerator,w.denominator
        self.unit = UNIT*self.d
        self.memo = {}

    def routes(self,h,b):
        for c,signals in LETTERS.items():
            if c>b:
                continue
            future = self.path(h-1,b-c)
            moved = hull((self.d*x+self.n*(y-x),self.d*y+self.n*(x-y)) for x,y in future)
            route = ((0,0),)
            for y in range(len(signals)):
                options = []
                for action in actions(c):
                    l,r = (counts(c,d)[y,action] for d in (0,1))
                    if self.keep:
                        left,right = (transform(moved,x,z) for x,z in zip(l,r))
                        options.extend(add(left,right))
                    else:
                        options.extend(transform(moved,sum(l),sum(r)))
                route = add(route,hull(options))
            yield c,route

    def path(self,h,b):
        b = min(b,3*h)
        if not h:
            return ((1,1),)
        if (h,b) not in self.memo:
            self.memo[h,b] = hull(v for _,path in self.routes(h,b) for v in path)
        return self.memo[h,b]

    def value(self,h,b,p=F(1,2)):
        return F(optimize(self.path(h,b),p),self.unit**h)

    def cut(self,h,b):
        """Infimum p >= 1/2 for strict improvement over all-passive, or None."""
        base = (self.unit*7//8)**h
        bounds = [F(base-y,x-y) for x,y in self.path(h,b) if x>base and x>y]
        if self.value(h,b)>F(7,8)**h:
            return F(1,2)
        return max(F(1,2),min(bounds)) if bounds else None


@lru_cache(None)
def informed(h,b):
    if not h:
        return F(1)
    return max(F(n,UNIT)*informed(h-1,b-c) for c,n in ((0,224),(2,231),(3,238)) if c<=b)
