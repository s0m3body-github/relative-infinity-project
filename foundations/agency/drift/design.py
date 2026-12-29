"""Choice of measurement with full, availability-only or no feedback over acquisition."""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from math import gcd

from .channel import A,H,D,margin,branch,canonical,reduce,prior


def start(h):
    return ((canonical(prior(h)),1),)


def weight(pool):
    return sum(k*sum(w) for w,k in pool)


def routes(law):
    """A pool is the distribution of terminal evidence given what reaches the selector."""
    @lru_cache(None)
    def marks(w,act):
        result = []
        for (x,y),new in branch(w,act,*law):
            factor,next_w = reduce(new)
            result.append(((abs(x),abs(y)),factor,canonical(next_w)))
        return result

    @lru_cache(None)
    def next_states(pool,action,access):
        groups = defaultdict(lambda: defaultdict(int))
        for w,k in pool:
            for mask,f,s in marks(w,action):
                label = s if access=="signed" else (mask if access=="live" else None)
                groups[label][s] += k*f
        out = defaultdict(int)
        for group in groups.values():
            divisor = gcd(*group.values())
            block = tuple(sorted((s,k//divisor) for s,k in group.items()))
            out[block] += divisor
        if sum(f*weight(b) for b,f in out.items())!=D*weight(pool):
            raise ArithmeticError("lost observations")
        return tuple(out.items())
    return next_states


def utilities(pool):
    # Return 8 times the probability mass of an optimal terminal decision.
    sign = safe = h = 0
    for w,k in pool:
        x = 4*(sum(w)+abs(margin(w,A)))
        sign += k*x
        safe += k*max(x,7*sum(w))
        h += k*4*(sum(w)+abs(margin(w,H)))
    return sign,safe,h,sign+safe,sign+h


def compare(law,h,limit):
    pool = start(h)
    series = {}
    for mode in ("fixed","live","signed"):
        advance = routes(law)

        @lru_cache(None)
        def visit(t,b):
            if not t:
                return utilities(b)
            trials = []
            for side in "IO":
                v = [0]*5
                for new,f in advance(b,side,mode):
                    for i,x in enumerate(visit(t-1,new)):
                        v[i] += x*f
                trials.append(v)
            return tuple(map(max,zip(*trials)))

        series[mode] = {n:tuple(F(v,8*weight(pool)*D**n) for v in visit(n,pool))
                        for n in range(1,limit+1)}
        visit.cache_clear()
    out = {}
    for n,z in series["signed"].items():
        fixed,live = series["fixed"][n],series["live"][n]
        if any(not x<=y<=v for x,y,v in zip(fixed,live,z)):
            raise ArithmeticError("information loss")
        x,s,u,late,topic = z
        if not (F(1,2)<=x<=s<=1 and x+s>=late and x+u>=topic):
            raise ArithmeticError("decision order")
        out[n] = dict(signed=x,fixed=fixed[0],live=live[0],safe=s,orientation=u,
                      late=(x+s-late)/2,topic=(x+u-topic)/2)
    return out
