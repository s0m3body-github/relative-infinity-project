"""Supporting prices and constructive mixtures on either side of policy ties."""
from fractions import Fraction as F
from functools import lru_cache

from .front_study import TASKS, DATA
from .front import branches, frontier, floor_value, survival
from .use import menu, replay


def price_interval(z, s):
    c = z["skip"][0][1]
    limits = z["optional"]
    if floor_value(limits, s) > c:
        return None
    low = max([F(0)]+[(v-c)/(s-u) for u,v in limits if u < s])
    high = min(((c-v)/(u-s) for u,v in limits if u > s), default=None)
    if high is not None and low > high:
        raise ArithmeticError("dual")
    return low, high


def middle(context, x, y, a, b):
    """Maximum mixed coefficient among the same programs at both ends."""
    def bound(mode):
        total = F(0)
        for (args,u,v), (other,r,t) in zip(branches(context,mode,x), branches(context,mode,y)):
            if args != other:
                raise ArithmeticError("order")
            total += max(((u+r)*i+(v+t)*j+(a*(r+t)+b*(u+v))*s)/2
                         for i,j,s,_,_ in menu(*args))
        return total
    return max(bound("skip"), bound("learn"))


def policies(context, w):
    """Attach the installed actions to every surviving vertex."""
    all_rows = {}
    for mode in ("skip","learn"):
        points = {(F(0),F(0)): ()}
        for args, u, v in branches(context, mode, w):
            raw = {((u+v)*s,u*x+v*y):rule for x,y,s,_,rule in menu(*args)}
            stage = {(a+x,b+y):prefix+(raw[x,y],) for x,y in frontier(raw)
                     for (a,b),prefix in points.items()}
            points = {point:stage[point] for point in frontier(stage)}
        all_rows.update({pt:(mode, program) for pt,program in points.items()})
    return all_rows


def payoff(context, policy, w):
    mode, program = policy
    s = c = F(0)
    for (args,u,v), rule in zip(branches(context,mode,w), program, strict=True):
        x,y,alive = replay(*args[:3],args[-1],rule)
        s += (u+v)*alive
        c += u*x+v*y
    return s,c


def witness(context, w, z, s, x, y):
    programs = policies(context, w)
    points = frontier(programs)
    if points != z["optional"]:
        raise ArithmeticError("frontier")
    c = z["skip"][0][1]
    if points[0][0] >= s:
        left = right = points[0]
        t = F(0)
    else:
        left, right = next((l,r) for l,r in zip(points,points[1:]) if l[0] < s <= r[0])
        t = (s-left[0])/(right[0]-left[0])
    # Move a little toward more survival while preserving strict credit.
    base = (1-t)*left[1]+t*right[1]
    for nxt in points:
        if nxt[0] >= s and nxt[1] > c and nxt[0] >= right[0]:
            left = right = nxt
            t = F(0)
    if left == right and left[0] == s:
        safer = [pt for pt in points if pt[0] > s]
        if safer:
            right = safer[0]
            base = left[1]
    if left != right and right[0] > s:
        t = (t+min(F(1), (left[1]-c)/(left[1]-right[1])))/2
    mix = (programs[left], programs[right])
    def at(q):
        a,b = (payoff(context, program, q) for program in mix)
        return tuple((1-t)*i+t*j for i,j in zip(a,b))
    a,b = at(w)
    if a < s or b <= c or base <= c:
        raise ArithmeticError("mixture")
    window = []
    for q in (x,y):
        u,v = at(q)
        d = survival(*context,q)["skip"][0][1]
        fraction = F(1)
        for edge, center in ((u-s,a-s), (v-d,b-c)):
            if edge < 0:
                fraction = min(fraction, center/(center-edge))
        window.append(w+(q-w)*fraction)
    return dict(at=w, floor=(s,c), attained=(a,b), right_weight=t, policies=mix,
                open=window, strict_both=a>s, gain=b-c)


def investigate(k):
    context = TASKS[k][:-1]
    a,h,p,copy,trusted = context
    data = DATA[k[:2]]["records"][str((1,h,p,copy,trusted))]
    vertices = {F(q) for q,z in data["vertices"]}
    pieces, points = [], {}
    @lru_cache(None)
    def row(q):
        return survival(*context,q)
    def segment(x,y,depth):
        w = (x+y)/2
        z, l, r = row(w), row(x), row(y)
        s, c = z["skip"][0]
        if 2*c != l["skip"][0][1]+r["skip"][0][1]:
            raise ArithmeticError("missing prior break")
        limits = price_interval(l,s), price_interval(r,s)
        entry = dict(ends=(x,y), survival=s, one_sided=[v is None for v in limits],
                     task_optimum=z["learn"][0], midpoint=w)
        if z["high"] > 0:
            entry["witness"] = witness(context,w,z,s,x,y)
        elif all(limits):
            u,v = limits
            for b0,b1 in ((u[0],v[0]),(u[1],v[1]),(u[0],v[1]),(u[1],v[0])):
                if b0 is not None and b1 is not None and middle(context,x,y,b0,b1) <= c+(b0+b1)*s/2:
                    entry["exclude"] = (b0,b1)
                    break
        if "witness" not in entry and "exclude" not in entry and depth < 5:
            points[str(w)] = z["high"] > 0
            segment(x,w,depth+1)
            segment(w,y,depth+1)
            return
        pieces.append(entry)
    for lo,hi in data["wins"]:
        seq = sorted({F(lo),F(hi)} | {v for v in vertices if F(lo)<v<F(hi)})
        for v in seq:
            points[str(v)] = row(v)["high"] > 0
        for x,y in zip(seq,seq[1:]):
            segment(x,y,0)
    return dict(flags=[], pieces=pieces, points=points)
