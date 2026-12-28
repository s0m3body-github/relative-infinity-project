"""Perturbation of storage versus perturbation of a hidden law during calibration."""
from fractions import Fraction as F
from functools import lru_cache

from .reset import B, HALF, deployment, readings
from .policy import REST, mix


def excess(h,p,keep=True):
    """Integer recursion in excess of passivity. No plan, controller or vector solver."""
    @lru_cache(None)
    def gain(t,x,y,z):
        if not t or not x+y:
            return 0
        wait = gain(t-1,x,y,z)
        def risk(a,b):
            immediate = (14*a-182*b-84*z)*224**(t-1)
            if keep:
                later = gain(t-1,112*a,14*b,63*z)+gain(t-1,98*a,0,49*z)
            else:
                later = gain(t-1,210*a,14*b,112*z)
            return immediate+later+28*wait
        return max(224*wait,risk(x,y),risk(y,x))
    a,b = p.numerator,p.denominator
    result = F(gain(h,a,a,2*(b-a)),2*b*256**h)
    gain.cache_clear()
    return result


@lru_cache(None)
def stored(mode,sense,u,preset):
    rows = {}
    for symbol,weights in readings(mode,sense,preset):
        rows[symbol] = tuple(F(u*v+(1-u)*weights[2],REST) for v in weights)
    return rows


def pair(mode,u,lag,memory,first=0,rules=(),preset=False):
    """Propagate the physical state at each boundary, averaging over hidden signs last."""
    reliability = u if memory else F(1)
    flip = F(0) if memory else (1-u*u)/2
    table = {}
    for i,(y,(a,b,c)) in enumerate(stored(mode,first,reliability,preset).items()):
        for _ in range(lag):
            a,b = (1-flip)*a+flip*b,flip*a+(1-flip)*b
        sense = rules[i] if rules else 0
        for z,(x,w,r) in stored(mode,sense,reliability,preset).items():
            table[y+z] = (a*x+b*w)/4,c*r/2
    return table


def distance(left,right):
    return sum(abs(sum(lhs)-sum(right[k])) for k,lhs in left.items())/2


def compare(mode,u):
    memory = pair(mode,u,2,True)
    drift = pair(mode,u,2,False)
    def run(truth,assumed):
        value = F(0)
        for key,(a,b) in truth.items():
            x,y = assumed[key]
            v = deployment(18,x/(x+y))
            value += (a+b)*mix(v,a/(a+b))
        return value*B**3
    return dict(memory=run(memory,memory),drift=run(drift,drift),
                mismatched=run(drift,memory),other=run(memory,drift),
                tv=distance(memory,drift))
