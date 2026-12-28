"""Compile an envelope offline. Run the finite-state machine using only a local symbol."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache

from .channel import UNIT, WAIT, counts, physical
from .edge import tape


def support(path,i):
    """Interior odds exposing a single vertex. Use a mediant, including infinite odds."""
    x,y = path[i]
    left = (path[i-1][1]-y,x-path[i-1][0]) if i else (0,1)
    right = (y-path[i+1][1],path[i+1][0]-x) if i+1<len(path) else (1,0)
    return left[0]+right[0],left[1]+right[1]


def compile_rack(plan,h):
    """At full stock a flag can implement every cheaper strategy. Keep reachable rows."""
    levels = [[] for _ in range(h)]
    def path(t):
        return plan.path(t,3*t)
    def best(t,u,v):
        scores = [(u*x+v*y,i) for i,(x,y) in enumerate(path(t))]
        return max(scores)

    @lru_cache(None)
    def emit(t,i):
        if not t:
            return 0
        l,r = support(path(t),i)
        def after(x,y):
            a,b = l*x,r*y
            return best(t-1,plan.d*a+plan.n*(b-a),plan.d*b+plan.n*(a-b))
        idle,k = after(224,224)
        candidates = [(idle,-WAIT,k,k,k)]
        for a in (0,1):
            closed,c = after(28,28)
            u,v = (counts(3,d)[1,a] for d in (0,1))
            if plan.keep:
                (z,m),(j,g) = (after(x,y) for x,y in zip(u,v))
            else:
                z,m = after(sum(u),sum(v))
                j,g = 0,m
            candidates.append((closed+z+j,-a,c,m,g))
        score,neg,c,m,g = max(candidates)
        x,y = path(t)[i]
        if score!=l*x+r*y:
            raise ArithmeticError("cannot realize plan with a flag")
        row = (-neg,emit(t-1,c),emit(t-1,m),emit(t-1,g))
        level = levels[h-t]
        if row not in level:
            level.append(row)
        return level.index(row)
    if emit(h,best(h,1,1)[1]):
        raise ArithmeticError("nonzero initial cell")
    return levels


def play(rows,w,*,preset=False,flip=False,matched=None):
    """State is time and cell. Only the environment and scorer see D.

    On the replay arm project to a dyadic lower bound after each transition.
    The missing mass bounds all future survival error by substochasticity.
    """
    pop = {(0,0):F(1,2),(0,1):F(1,2)}
    fuel = error = F(0)
    law = []
    scale = 1<<192
    for t,level in enumerate(rows):
        dest = defaultdict(F)
        hits = [[F(0),F(0)] for _ in level]
        for (i,d),mass in pop.items():
            a,c,m,g = level[i]
            def advance(node,amount):
                if amount:
                    dest[node,d] += amount*(1-w)
                    dest[node,1-d] += amount*w
            if a==WAIT:
                advance(c,mass*F(7,8))
                continue
            fuel += mass*3
            if flip:
                a ^= 1
            env = tape(d) if preset else physical(3,d,5+(t%2),t%2,1-(t%2))
            advance(c,mass*sum(env[0,WAIT])/UNIT)
            no,yes = [mass*n/UNIT for n in env[1,a]]
            hits[i][0] += no
            hits[i][1] += yes
            if matched is not None and matched[t] is not None:
                chance = matched[t][i]
                no,yes = (no+yes)*(1-chance),(no+yes)*chance
            advance(m,no)
            advance(g,yes)
        law.append([y/(x+y) if x+y else F(0) for x,y in hits])
        if matched is not None:
            for key,amount in dest.items():
                dest[key] = F(int(amount*scale),scale)
                error += F(1,scale)
        pop = dest
    live = sum(pop.values())
    return dict(live=live,upper=live+error,fuel=fuel,law=law)
