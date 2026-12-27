"""Plan conditional play given one timely companion check and later mechanical feedback."""
from functools import lru_cache
from math import sqrt,comb
import numpy as np
from ..circulation import policy,service
from . import route

ZERO = service.ZERO
D,L = service.D,policy.BASE
LEVEL = policy.LEVEL
M = len(LEVEL)


def add(*a):
    return sum(z[0] for z in a),sum(z[1] for z in a)


def positive_difference(a,b):
    return bool(service.positive((a[0]-b[0],a[1]-b[1])))


def compile_joint(g):
    # One prior over fixed exposures. Ordered paths, no binomial factor in
    # their masses. Four times the total excess over using zeros from here.
    den = (2*L)**(2*g-1)*D**g
    next_values = {}
    plan = {}
    @lru_cache(None)
    def outcomes(r,w):
        # Apply the immediate excess and all previously received quantum wins.
        row = []
        for level in LEVEL:
            a = (-D,4*level)
            for i in range(r):
                a = service.success(a,level if i<w else -level)
            row.append(a)
        return row

    def future(j,r,w):
        a,b,c = (next_values.get((j+k,r,w),ZERO) for k in range(3))
        return add(a,b,b,c)
    for t in range(g-1,-1,-1):
        layer = {}
        h = 2*t+1
        after = (2*L)**(2*(g-t-1))
        weights = [[(L+v)**j*(L-v)**(h-j) for v in LEVEL] for j in range(h+1)]
        for r in range(t+1):
            scale = after*D**(g-1-r)
            for w in range(r+1):
                terms = outcomes(r,w)
                for j,side in enumerate(weights):
                    margin = tuple(scale*sum(a[b]*z for a,z in zip(terms,side)) for b in (0,1))
                    active = add(margin,future(j,r+1,w),future(j,r+1,w+1))
                    fixed = future(j,r,w)
                    pick = positive_difference(active,fixed)
                    plan[t,j,r,w] = pick
                    layer[j,r,w] = active if pick else fixed
        next_values = layer
    gain = add(next_values[0,0,0],next_values[1,0,0])
    return plan,.75+service.value(gain,4*M*g*den)


def forward(g,plan):
    # Actual joint masses at each reachable record, independent of the
    # backwards recurrence. Includes the real striker and contact window.
    v = np.array(LEVEL)/L
    # In calibration mode
    # no correction is requested at either site, both signs are evidence.
    p = np.array([route.run(1,1,a,a*a,0.,extra=200)["motion"] for a in v])
    lo,hi = [service.touch(bit,10,.04)["seen"] for bit in (0,1)]
    observed = lo+(hi-lo)*p
    q = (1+v)/2
    curr = {(0,0,0):(1-q)/M,(1,0,0):q/M}
    total = visits = 0.
    widths = []
    for t in range(g):
        widths.append(len(curr))
        following = {}
        for (j,r,w),mass in curr.items():
            act = plan[t,j,r,w]
            total += mass@(p if act else np.full(M,.75))
            visits += act*mass.sum()
            if t==g-1:
                continue
            for z in range(int(act)+1):
                trial = mass
                if act:
                    trial = trial*(observed if z else 1-observed)
                for b in range(3):
                    tag = j+b,r+int(act),w+z
                    following[tag] = following.get(tag,0.)+trial*comb(2,b)*q**b*(1-q)**(2-b)
        curr = following
    return float(total/g),float(visits),widths


def side(g):
    cells = [policy.law(2*t+1) for t in range(g)]
    def avg(key):
        return sum(y[key] for y in cells)/g
    first = policy.law(1)
    return dict(side=avg("trained"),tape=avg("redraw"),reversed=avg("reversed"),
                prompt=first["trained"],blind=first["fixed"],informed=first["informed"],
                delayed=sum(policy.law(2*t)["trained"] for t in range(g))/g,
                both_early=sum(policy.law(2*t+2)["trained"] for t in range(g))/g,
                visits=sum(sum(x["enable"]) for x in cells)/M,
                first=first["threshold"],last=cells[-1]["threshold"])


def study(g):
    data = side(g)
    table,joint = compile_joint(g)
    score,visits,widths = forward(g,table)
    wins = service.compile_plan(g)["score"]
    error = abs(score-joint)
    ok = (max(wins,data["side"])<=joint+1e-10 and joint<=data["informed"]+1e-10
          and data["tape"]<=data["blind"]+1e-10 and error<1e-10)
    return dict(flags=[] if ok else ["choice"],games=g,**data,wins=wins,joint=joint,
                score=score,error=error,joint_visits=visits,live=widths,entries=len(table))
