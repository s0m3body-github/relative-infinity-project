"""Plan exploration in a hidden two-material stream without observing the material."""
from fractions import Fraction
from functools import lru_cache
import numpy as np
from ..circulation import service
from . import route

START = (1,0,1,0)


def evolve(state,z,a,b):
    # Entries are unnormalized probabilities on independent and shared
    # damage respectively. Multiply by 4b on every step, in Z[sqrt(2)].
    h,k,x,y = state
    if z is None:  # no informative record
        h,k,x,y = 4*h,4*k,4*x,4*y
    else:
        t = 2*z-1
        h,k,x,y = 2*h,2*k,2*x+2*t*y,2*y+t*x
    return ((b-a)*h+a*x,(b-a)*k+a*y,(b-a)*x+a*h,(b-a)*y+a*k)


def compile_table(g,s):
    p = Fraction(str(s))
    a,b = p.numerator,p.denominator
    unit = 4*b
    factors = [unit**i for i in range(g+1)]
    table = {}

    @lru_cache(None)
    def best(n,state):
        if not n:
            return 0,0
        # A fixed answer does not teach the type. Under persistence,
        # all such plays can be moved to the end of the service.
        idle = best(n-1,evolve(state,None,a,b)) if a else (0,0)
        fail = best(n-1,evolve(state,0,a,b))
        win = best(n-1,evolve(state,1,a,b))
        h,k,x,y = state
        # Four times the immediate excess over 3/4 with future
        # denominators accounted for, plus the two continuation values.
        take = (factors[n]*(2*y-x-h)+fail[0]+win[0],
                factors[n]*(x-y-k)+fail[1]+win[1])
        active = bool(service.positive((take[0]-idle[0],take[1]-idle[1])))
        table[n,state] = active
        return take if active else idle

    value = best(g,START)
    score = .75+service.value(value,8*g*factors[g])
    best.cache_clear()
    return score,table,a,b


def policy(g,s):
    score,table,a,b = compile_table(g,s)
    return dict(score=score,first=table[g,START],cells=len(table))


@lru_cache(None)
def physical():
    # Complete correction, both allowed channels. Only motion is returned.
    p = [route.run(1,1,0.,float(c),0.)["motion"] for c in (0,1)]
    visits = [service.touch(z,10,.04)["seen"] for z in (0,1)]
    late = [service.touch(z,2,.04)["seen"] for z in (0,1)]
    return np.array(p),visits,late


def forward(g,table,a,b):
    p,v,late = physical()
    live = v[0]+p*(v[1]-v[0])
    short = late[0]+p*(late[1]-late[0])
    # Track actual, early, inverted and independent tape in parallel.
    # Tape mass is over the unrelated donor type. The live material is
    # independent of it and retains the symmetric marginal at every step.
    observation = np.array([live,short,1-live,live])
    reward = np.array([p,p,p,[p.mean(),p.mean()]])-.75
    step = np.array([[b-a,a],[a,b-a]])/b
    current = {START:np.ones((4,2))/2}
    gains = np.zeros(4)
    trials = 0.
    widths = []
    for n in range(g,0,-1):
        widths.append(len(current))
        future = {}
        for state,mass in current.items():
            active = table[n,state]
            if active:
                gains += (reward*mass).sum(axis=1)
                trials += mass[0].sum()
            if n==1 or (not active and a==0):
                continue
            for z in ((0,1) if active else (None,)):
                q = mass if z is None else mass*(observation if z else 1-observation)
                next_state = evolve(state,z,a,b)
                future[next_state] = future.get(next_state,0.)+q@step
        current = future
    return [float(.75+t/g) for t in gains],float(trials),max(widths)


def check(g,s):
    score,table,a,b = compile_table(g,s)
    (fresh,miss,invert,tape),trials,width = forward(g,table,a,b)
    first = table[g,START]
    after = [table[g-1,evolve(START,z,a,b)] for z in (0,1)] if first and g>1 else []
    err = abs(fresh-score)
    # Even revelation of the previous material cannot justify a play
    # when both transition probabilities are at most 1/sqrt(2).
    forbidden = 2*max(a,b-a)**2<=b*b
    ok = err<1e-10 and max(miss,tape)<=.75+1e-10 and (
        not forbidden or (not first and score==.75))
    return dict(flags=[] if ok else ["choice"],games=g,change=s,score=score,first=first,
                active_after_loss_win=after,motion=fresh,trials=trials,live_width=width,
                inverted=invert,miss=miss,tape=tape,forbidden=forbidden,error=float(err))
