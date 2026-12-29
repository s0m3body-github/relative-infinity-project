"""Check the cost comparison with signed observations on four persistent worlds."""
from fractions import Fraction as F
from functools import lru_cache

from ..odds.finance import outcomes
from .budget import mass
from .line import pickup
from .meter import SIGNS, correct, live


def direct(j,fee,loop):
    # Unnormalized masses for (C, CA) in the order of SIGNS. No unsigned compression.
    @lru_cache(None)
    def visit(z,n,m):
        if not n:
            hit = max(m[0]+m[3],m[1]+m[2])
            return max(mass(z,1)*hit, mass(z,2)*sum(m) if loop else 0)
        value = 128*sum(r*visit(s,n-1,m) for s,r in outcomes(z,0))
        if z[0]>fee:
            for i in (0,1):
                h = [tuple(w*(8+j*sign*u[i]) for u,w in zip(SIGNS,m)) for sign in (-1,1)]
                take = sum(r*(16*visit(s,n-1,m)+7*sum(visit(s,n-1,a) for a in h))
                           for s,r in outcomes(z,fee))
                value = max(value,take)
        return value
    return visit


@lru_cache(None)
def fifth(z,n,fee,needed=5):
    """Greatest chance to get enough replies and survive one final pass, times 32*256**n."""
    if not n:
        return mass(z,1) if not needed else 0
    if n<needed:
        return 0
    hold = sum(8*r*fifth(s,n-1,fee,needed) for s,r in outcomes(z,0))
    if not needed or z[0]<=fee:
        return hold
    take = sum(r*(fifth(s,n-1,fee,needed)+7*fifth(s,n-1,fee,needed-1))
               for s,r in outcomes(z,fee))
    return max(hold,take)


def replay(case,start,slots):
    """Play the availability policy on signed tickets. Cut dependence on the body's A."""
    @lru_cache(None)
    def policy(z,n,i,h):
        best,ties = case.visit(z,n,i,h,"available")
        return next(key for key in ties if case.step(z,n,i,h,"available",key)==best)

    # The donor has an independent actuator. Its record controls the same commands,
    # costs and repetition decisions. An uncorrected single pass is then fair.
    @lru_cache(None)
    def run(world,z,n,i,h,x,y):
        if not n:
            a = world[0]*world[1]
            single,two = mass(z,1),mass(z,2)
            denom = live(case.j,abs(x))*live(case.j,abs(y))
            double = case.loop and two*denom>single*correct(case.j,abs(x),abs(y))
            if double:
                return F(two,32),F(two,32),F(two,32),F(1),F(1),F(0)
            vote = (1 if x>=0 else -1)*(1 if y>=0 else -1)
            return F(single*(vote==a),32),F(single,64),F(single,32),F(1),F(0),F(0)
        action = policy(z,n,i,h)
        buy = action!="-"
        side = action=="O"
        draws = pickup(F(case.j,8),world[side]) if buy else {0:F(1)}
        out = [F(0)]*5+[F(int(buy))]
        for state,r in outcomes(z,case.fee*buy):
            for mark,w in draws.items():
                if w:
                    dx,dy = (0,mark) if side else (mark,0)
                    future = run(world,state,n-1,i+abs(dx),h+abs(dy),x+dx,y+dy)
                    for k,v in enumerate(future):
                        out[k] += v*r*w/32
        return tuple(out)

    rows = [run(world,start,slots,0,0,0,0) for world in SIGNS]
    means = tuple(sum(col)/4 for col in zip(*rows))
    if (means[0],*means[2:])!=case.row(start,slots)["available"]:
        raise ArithmeticError("signed replay")
    return dict(zip(("correct","replaced","survival","at_terminal","double","attempts"),means))
