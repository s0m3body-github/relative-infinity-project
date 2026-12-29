"""Exact attainable contrasts for each of the two regimes in one mortal history."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from ..receipts.bridge import transit
from ..receipts.use import menu
from .prior import H, marks, histories

SCALE = 2**20
ROUND = 32*128


def encoded(q,scale):
    result = int(q*scale)
    if F(result,scale) != q:
        raise ArithmeticError("ticket scale")
    return result


M = tuple((encoded(x,128),encoded(y,128)) for x,y in marks(True))


def front(points):
    """Undominated vertices ordered by decreasing reset payoff."""
    rows = []
    for x,y in sorted(set(points),reverse=True):
        if rows and rows[-1][1] >= y:
            continue
        while len(rows) > 1:
            a,b = rows[-2]
            u,v = rows[-1]
            if (v-b)*(u-x) > (y-v)*(a-u):
                break
            rows.pop()
        rows.append((x,y))
    return tuple(rows)


def sum_front(arrays):
    """Independent decisions after different observed inputs. Merge sorted edge slopes."""
    x = y = 0
    slopes = []
    for a in arrays:
        x += a[0][0]
        y += a[0][1]
        for (u,v),(s,t) in zip(a,a[1:]):
            slopes.append((F(u-s,t-v), u-s,t-v))
    result = [(x,y)]
    for _,dx,dy in sorted(slopes):
        x -= dx
        y += dy
        result.append((x,y))
    return front(result)


def scale(points,u,v):
    return tuple((x*u,y*v) for x,y in points)


@lru_cache(None)
def terminal(a,copy,trust):
    return front((encoded(x,SCALE),encoded(y,SCALE))
                 for x,y,_,_,_ in menu(a,1,H,copy,trust))


@lru_cache(None)
def outcomes(a,fee):
    return tuple((z,encoded(weight,32)) for z,weight in transit(a,fee).items())


@lru_cache(None)
def payable(a,n,fee,copy,trust,limit):
    if not n:
        return terminal(a,copy,trust)
    possible = []
    for take in range(1+int(limit>0 and a[0]>fee)):
        contributions = []
        for state,r in outcomes(a,fee*take):
            future = payable(state,n-1,fee,copy,trust,min(n-1,limit-take))
            for u,v in M if take else ((128,128),):
                contributions.append(scale(future,u*r,v*r))
        possible.extend(sum_front(contributions))
    return front(possible)


@lru_cache(None)
def reserves(a,plan,fee):
    if not plan:
        return ((a,1),)
    out = {}
    for z,weight in outcomes(a,fee*plan[0]):
        for key,mass in reserves(z,plan[1:],fee):
            out[key] = out.get(key,0)+weight*mass
    return tuple(out.items())


@lru_cache(None)
def measures(n,sensor):
    if not n or sensor == "erase":
        return ((128**n,128**n),)
    if sensor == "count":
        return tuple(histories(n,True)[0].values())
    if sensor == "raw":
        return tuple((a*x,b*y) for a,b in measures(n-1,sensor) for x,y in M)
    # One overwriteable sign. Initialize negative. Stay unchanged on silence.
    r = 128**n-16**n
    pos = (9*r//16,10*r//16)
    return (pos,tuple(128**n-v for v in pos))


def scheduled(a,plan,fee,copy,trust,sensor="count"):
    blocks = []
    n = sum(plan)
    for z,r in reserves(a,plan,fee):
        for x,y in measures(n,sensor):
            w = r*128**(len(plan)-n)
            blocks.append(scale(terminal(z,copy,trust),x*w,y*w))
    return sum_front(blocks)


def mix(rows,oracle):
    """Minimize the larger shortfall. Return the supporting odds and active vertices."""
    x,y = oracle
    for j,(u,v) in enumerate(rows):
        if x-u >= y-v:
            if j == 0:
                return F(x-u),F(0),(u,v),(u,v),F(0)
            a,b = rows[j-1]
            q = F(a-u,a-u+v-b)
            t = F(y-b-x+a,a-u+v-b)
            return x-a+t*(a-u),q,(a,b),(u,v),t
    return F(y-rows[-1][1]),F(1),rows[-1],rows[-1],F(0)


def gap(rows,oracle):
    return mix(rows,oracle)[0]


def verify(a,n,fee,copy,trust,q):
    """A scalar dynamic program using unnormalized evidence masses."""
    @lru_cache(None)
    def visit(a,n,u,v):
        if not n:
            return max(u*encoded(x,SCALE)+v*encoded(y,SCALE)
                       for x,y,_,_,_ in menu(a,1,H,copy,trust))
        choices = []
        for cost in (0,fee):
            if a[0] <= cost:
                continue
            choices.append(sum(r*visit(s,n-1,u*i,v*j) for s,r in outcomes(a,cost)
                               for i,j in (M if cost else ((128,128),))))
        return max(choices)
    return F(visit(a,n,q.denominator-q.numerator,q.numerator),q.denominator)


def compare(a,n,fee,copy,trust):
    args = fee,copy,trust
    skip = scheduled(a,(0,)*n,*args)
    ideal = skip[0][0],skip[-1][1]
    plans = list(product((0,1),repeat=n))
    single = (1,)+(0,)*(n-1)
    every = (1,)*n
    grid = {plan:scheduled(a,plan,*args) for plan in plans}
    curves = dict(blind=skip,first=grid[single],last=grid[single[::-1]],
                  every=scheduled(a,every,*args,"raw"),
                  count=grid[every],bit=scheduled(a,every,*args,"bit"),
                  erased=scheduled(a,every,*args,"erase"),
                  fixed=front(pt for row in grid.values() for pt in row),
                  one=payable(a,n,*args,1),adaptive=payable(a,n,*args,n))
    denominator = SCALE*ROUND**n
    value = {k:gap(v,ideal)/denominator for k,v in curves.items()}
    active = curves["adaptive"]
    risk,q,_,_,_ = mix(active,ideal)
    if risk != (1-q)*ideal[0]+q*ideal[1]-verify(a,n,*args,q):
        raise ArithmeticError("minimax support")
    if (curves["every"] != curves["count"] or min(value.values()) < 0
            or value["adaptive"] > min(value.values())
            or value["one"] > value["blind"] or value["fixed"] > value["blind"]
            or not value["count"] <= value["bit"] <= value["erased"]):
        raise ArithmeticError("access order")
    return dict(**value,prior=q,oracle=[F(v,denominator) for v in ideal],width=len(active))
