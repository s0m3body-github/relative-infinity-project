"""Support and convex mixing for a pair of finite physical outcomes."""
from fractions import Fraction as F

from .contacts import H
from .use import menu, task, training
from .bridge import transit, lifetime, STATION, ADMIT, BENEFIT
from .price import lines, outcomes, active


def frontier(points):
    """Undominated upper hull. For a tie retain the most protected point."""
    highest = {}
    for x, y in points:
        if x not in highest or y > highest[x]:
            highest[x] = y
    selected = []
    for x, y in sorted(highest.items()):
        while selected and y >= selected[-1][1]:
            selected.pop()
        while len(selected) > 1:
            a, b = selected[-2]
            c, d = selected[-1]
            if (d-b)*(x-c) > (y-d)*(c-a):
                break
            selected.pop()
        selected.append((x, y))
    return selected


def floor_value(points, s):
    if s <= points[0][0]:
        return points[0][1]
    for (x,y), (u,v) in zip(points, points[1:]):
        if s <= u:
            return y+(v-y)*(s-x)/(u-x)
    raise ArithmeticError("unachievable floor")


def branches(context, mode, w):
    a,h,p,copy,trusted = context
    signals = [(1-w, w)]
    if mode == "learn":
        signals = [((1-w)*lo*STATION, w*hi*STATION) for _, lo, hi in training(p)]
        signals += [((1-w)*(1-STATION), w*(1-STATION))]
    for state, weight in transit(a, int(mode != "skip")).items():
        for u, v in signals:
            yield (state,h,p,copy,trusted), weight*u, weight*v


def boundary(context, mode, w):
    hull = [(F(0), F(0))]
    for args, u, v in branches(context, mode, w):
        local = frontier([((u+v)*s,u*x+v*y) for x,y,s in lines(*args)])
        hull = frontier((a+c,b+d) for a,b in hull for c,d in local)
    return hull


def support(context, mode, w, price):
    return sum(max(u*x+v*y+price*(u+v)*s for x,y,s,_,_ in menu(*args))
               for args, u, v in branches(context, mode, w))


def survival(a, h, p, copy, trusted, w):
    args = a,h,p,copy,trusted
    scores = outcomes(*args, 1, w)
    hulls = {mode: boundary(args, mode, w) for mode in ("learn", "matched", "skip")}
    for mode, points in hulls.items():
        if points[0] != (scores[mode][2], scores[mode][0]):
            raise ArithmeticError("unprotected tie")
    hulls["optional"] = frontier(hulls["skip"]+hulls["learn"])
    hulls["erased"] = frontier(hulls["matched"]+hulls["learn"])
    for mode, points in hulls.items():
        arms = {"optional": ("skip","learn"), "erased": ("matched","learn")}.get(mode, (mode,))
        for (x,y),(u,v) in zip(points, points[1:]):
            price = (y-v)/(u-x)
            if max(support(args, m, w, price) for m in arms) != y+price*x:
                raise ArithmeticError("support line")
    best, low, high = scores["skip"]
    matched = scores["matched"]
    price = (best-scores["learn"][0])/(scores["learn"][2]-high) if scores["learn"][2] < high else None
    return dict(**hulls, bounds=scores, high=floor_value(hulls["optional"],high)-best,
                low=floor_value(hulls["optional"],low)-best,
                on_bill=floor_value(hulls["erased"],matched[2])-matched[0],
                endpoint_ratio=price, birth_gain=ADMIT**2*BENEFIT*(scores["learn"][0]-best))


def interval():
    """Compute every exposed change and survival comparison in the chosen open interval."""
    a = 2,4
    args = 1,H,False,False
    lo, hi = F(27,37), F(7,9)
    knots = {lo,hi}
    for fee in (0,1):
        for state in transit(a, fee):
            for q in active(state, *args):
                knots.add(q)
                if fee:
                    for _, x, y in training(H):
                        knots.add(q*x/((1-q)*y+q*x))
    knots = sorted(w for w in knots if lo <= w <= hi)
    def gaps(w):
        z = outcomes(a, *args, 1, w)
        return tuple(v for mode in ("skip","matched")
                     for v in (z["learn"][2]-z[mode][1], z["learn"][1]-z[mode][2]))
    def signs(w):
        x = gaps(w)
        return tuple("loss" if x[j] < 0 else "gain" if x[j+1] > 0 else "overlap"
                     for j in (0,2))
    breaks = set(knots)
    for x,y in zip(knots,knots[1:]):
        u, v = (2*x+y)/3, (x+2*y)/3
        for b,c in zip(gaps(u),gaps(v)):
            if c != b:
                root = u-b*(v-u)/(c-b)
                if x < root < y:
                    breaks.add(root)
    order = sorted(breaks)
    law = {state: task(state,*args,F(3,4)) for state in transit(a,1)}
    return dict(segments={(x,y):signs((x+y)/2) for x,y in zip(order,order[1:])},
                exact={w:signs(w) for w in order[1:-1]}, rules=law,
                station=lifetime(a,*args,F(3,4),1))
