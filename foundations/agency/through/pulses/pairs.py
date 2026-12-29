"""Identify the fraction passing an input from two commands per preparation."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import lcm
from ..tag import TYPES

PAIR = tuple(product(range(6),repeat=2))
MODES = tuple(tuple((1 if i%2==0 else -1)*int(i//2==k) for k in range(3)) for i in range(6))
BASIS = TYPES[::2]
ROWS = tuple(zip(*[(1, *MODES[i], *MODES[j],
                    *(u*v for u,v in product(MODES[i],MODES[j]))) for i,j in PAIR]))
PASS = tuple(int(i>=4) for i,j in PAIR)
CHANGE = tuple(int(i!=j) for i,j in PAIR)


def sample(codes):
    counts = Counter(codes)
    return tuple(F(counts[i],counts.total()) for i in range(36))


def log(world):
    """Four joint outcome frequencies at each ordered pair of commands."""
    table = []
    nonzero = [(i,j,p) for (i,j),p in zip(PAIR,world) if p]
    for x,y in product(range(4),repeat=2):
        law = [F(0)]*4
        for i,j,p in nonzero:
            law[2*(TYPES[i][x]<0)+(TYPES[j][y]<0)] += p
        table.append(tuple(law))
    return table


def decode(table):
    a,b,d = [],[],[]
    for pp,pm,mp,mm in table:
        if min(pp,pm,mp,mm)<0 or pp+pm+mp+mm!=1:
            raise ValueError("invalid frequencies")
        a.append(pp+pm-mp-mm)
        b.append(pp+mp-pm-mm)
        d.append(pp+mm-pm-mp)
    def moment(row,u,v):
        return sum(z*i*j for z,(i,j) in zip(row,product(u,v)))*F(1,16)
    first = tuple(moment(a,u,BASIS[0]) for u in BASIS)
    second = tuple(moment(b,BASIS[0],v) for v in BASIS)
    joint = tuple(moment(d,u,v) for u,v in product(BASIS,repeat=2))
    for k,(x,y) in enumerate(product(range(4),repeat=2)):
        left = [u[x] for u in BASIS]
        right = [v[y] for v in BASIS]
        if (dot(first,left)!=a[k] or dot(second,right)!=b[k] or
            dot(joint,[u*v for u,v in product(left,right)])!=d[k]):
            raise ValueError("commands inconsistent with a fixed pair distribution")
    return (F(1),*first,*second,*joint)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True) if x and y)


def moments(world):
    return tuple(dot(row,world) for row in ROWS)


def blind(obs):
    return abs(obs[3]),1-abs(obs[1])-abs(obs[2])


def zero_bounds(obs):
    if any(obs[1:7]):
        raise ValueError("single-pulse bias")
    c = obs[7:]
    diagonal = c[::4]
    drift = (1+sum(map(abs,c))-sum(map(abs,diagonal))-sum(diagonal))*F(1,2)
    return sum(map(abs,c[6:])),1-sum(map(abs,c[:6])),drift


def scaled(v):
    den = lcm(*(F(z).denominator for z in v))
    return [int(z*den) for z in v], den


def optimize(obs,cost,cap=None):
    """Use a numerical basis finder, certifying every bound with integers."""
    from scipy.optimize import linprog
    rhs,units = scaled((*obs,cap) if cap is not None else obs)
    budget = dict(A_ub=[CHANGE],b_ub=rhs[16:]) if cap is not None else {}
    result = linprog(cost,A_eq=ROWS,b_eq=rhs[:16],method="highs-ds",**budget)
    if not result.success:
        raise ValueError(result.message)
    w,den = scaled([F(float(z)).limit_denominator(100000) for z in result.x])
    y,mul = scaled([F(float(z)).limit_denominator(100000)
                    for z in (*result.eqlin.marginals,*result.ineqlin.marginals)])
    if min(w)<0 or any(dot(row,w)!=r*den for row,r in zip(ROWS,rhs)):
        raise ArithmeticError("primal")
    if len(y)>16 and (y[-1]>0 or dot(w,CHANGE)>rhs[-1]*den):
        raise ArithmeticError("cap")
    columns = zip(*(ROWS+(CHANGE,) if len(y)>16 else ROWS))
    if any(dot(col,y)>mul*c for col,c in zip(columns,cost,strict=True)):
        raise ArithmeticError("dual")
    if dot(w,cost)*mul!=dot(y,rhs)*den:
        raise ArithmeticError("duality")
    cert = dict(weights={str(i):str(F(v,den*units)) for i,v in enumerate(w) if v},
                dual=[str(F(i,mul)) for i in y])
    return F(dot(w,cost),units*den), cert


def bounds(obs,cap=None):
    lo,w = optimize(obs,PASS,cap)
    hi,v = optimize(obs,tuple(-x for x in PASS),cap)
    return (lo,-hi), (w,v)


def identify(world,cap=None):
    return bounds(decode(log(world)),cap)
