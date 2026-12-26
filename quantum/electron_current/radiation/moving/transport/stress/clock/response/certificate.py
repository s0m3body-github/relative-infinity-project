"""Enclose the continuum observables by bracketing the invariant pole in Arb."""
from dataclasses import dataclass
from flint import arb, arb_mat, ctx
import numpy as np

MASSES = ("0.20", "0.35", "0.80")
SIGNS = (1, -1)


@dataclass(frozen=True)
class Level:
    mass: arb
    x: arb
    y: arb
    row: tuple


def integral(s, a, b):
    t = s-a*a-b*b
    d = 4*a*a*b*b-t*t
    if not (t > 0 and d > 0):
        raise ValueError("outside the selected subthreshold interval")
    r = d.sqrt()
    return 2*(arb.pi()-(r/t).atan())/r


def calibration():
    return integral(arb(".98")**2, arb(".2"), arb(".8"))


def pole(a, b, j):
    eta = arb(".01")
    ref = calibration()
    def invariant(q):
        return a*a+b*b+2*a*b*q

    def residual(q):
        return (1+j*eta)*integral(invariant(q), a, b)-ref

    lo, hi = arb(1)/2, 1-arb(1)/65536
    if not (residual(lo) < 0 < residual(hi)):
        raise ArithmeticError("unbracketed pole")
    for _ in range(100):
        mid = (lo+hi)/2
        test = residual(mid)
        if test < 0:
            lo = mid
        elif test > 0:
            hi = mid
        else:
            raise ArithmeticError("insufficient precision for bisection")
    s = invariant(lo.union(hi))
    t = s-a*a-b*b
    ell = integral(s, a, b)
    den = 2*s*(2+t*ell)
    x = ((s+b*b-a*a)*ell+(s+a*a-b*b)/(a*a))/den
    y = ((s+a*a-b*b)*ell+(s+b*b-a*a)/(b*b))/den
    z = -2*ell*(4*a*a*b*b-t*t)/den
    row = (2*a*a*x, 2*b*b*y, z, z*j*eta/(2*(1+j*eta)))
    if not (x > 0 and y > 0 and z < 0 and sum(row[:3]).overlaps(arb(1))):
        raise ArithmeticError("scale or sign")
    return Level(s.sqrt(), x, y, row)


def levels(a):
    return [pole(arb(a), arb(".80"), j) for j in SIGNS]


def combine(pair, values):
    m, n = (r.mass for r in pair)
    if not n > m:
        raise ValueError("unresolved gap")
    u, v = values
    return (u+v)/(m+n), (v-u)/(n-m)


def ratio(pair, values):
    a, r = combine(pair, values)
    if not abs(a) > 0:
        raise ValueError("blind mean")
    return r/a


def density(pair, u, v):
    return ratio(pair, [r.mass*(u*r.x+v*r.y) for r in pair])


def response_matrix(families):
    rows = []
    for pair in families:
        columns = [combine(pair, [r.mass*r.row[k] for r in pair]) for k in range(4)]
        rows.extend(map(list, zip(*columns)))
    return arb_mat(rows)


def fit(rows, target):
    a, b = rows[:2]
    d = a.x*b.y-a.y*b.x
    if not abs(d) > 0:
        raise ValueError("singular pair")
    u = (target[0]*b.y-target[1]*a.y)/d
    v = (target[1]*a.x-target[0]*b.x)/d
    return (u, v), [1-u*r.x-v*r.y for r in rows]


def optimum(rows):
    if len(rows) != 3:
        raise ValueError("expected three compositions")
    c = [r.x*s.y-s.x*r.y for r, s in zip(rows[1:]+rows[:1], rows[2:]+rows[:2])]
    if not all(abs(v) > 0 for v in c):
        raise ValueError("unresolved minor")
    g = sum(c)/sum(map(abs, c))
    weights, residuals = fit(rows, [1-g if v > 0 else 1+g for v in c])
    if not all(abs(e).overlaps(abs(g)) for e in residuals):
        raise ArithmeticError("primal and dual disagree")
    return abs(g), weights, residuals


def critical(count, families):
    inv = sum(1/arb(a)**2 for a in MASSES[:count])
    eta, b = arb(".01"), arb(".80")
    r0 = b*(inv/(2*(1+eta**2))).sqrt()
    multiplier = calibration()*b/(2*(1+eta**2)*inv).sqrt()
    ratios = [ratio(pair, [r.mass*(r.x+r0*(1+j*eta)*r.y)
                           for j, r in zip(SIGNS, pair)]) for pair in families[:count]]
    return multiplier, ratios


def show(x):
    if isinstance(x, (list, tuple)):
        return [show(y) for y in x]
    if not x.is_finite() or not x.rad() < arb("1e-16"):
        raise ArithmeticError("enclosure too wide")
    return x.str(18)


def summary():
    ctx.prec = 192
    data = [levels(a) for a in MASSES]
    pairs = []
    for pair in data:
        period = 2*arb.pi()/(pair[1].mass-pair[0].mass)
        pairs.append(dict(levels=[dict(mass=show(r.mass), x=show(r.x), y=show(r.y),
                                       response=show(r.row)) for r in pair],
                          period=show(period), period_mid=float(period)))
    eq = data[-1]
    d = density(eq, 1, 1)
    escape = eq[0].x/eq[1].x
    mimicked = ratio(eq, [eq[0].mass*eq[0].x, eq[1].mass*eq[1].x*escape])
    flags = []
    if not (d < -1 and mimicked.overlaps(arb(1)) and
            abs(pairs[-1]["period_mid"]-43172.279299) < 1e-4):
        flags.append("equal")
    minimax = []
    for j in range(2):
        rows = [p[j] for p in data]
        gap, weights, residuals = optimum(rows)
        exact, missed = fit(rows, [1, 1])
        minimax.append(dict(error=show(gap), weights=show(weights), residuals=show(residuals),
                            fit_two=show(exact), missed_third=show(missed[2])))
    matrices = []
    for i in (1, 2):
        matrix = response_matrix([data[0], data[i]])
        det = matrix.det()
        solution = matrix.solve(arb_mat([[1]]*4))
        sol = [solution[k, 0] for k in range(4)]
        if not (det < 0 and all(x.overlaps(arb(y)) for x, y in zip(sol, (1, 1, 1, 0)))):
            flags.append("rank")
        rows = [[matrix[k, j] for j in range(4)] for k in range(4)]
        matrices.append(dict(second=MASSES[i], rows=show(rows), det=show(det),
                             solution=show(sol), condition2=np.linalg.cond(np.array(rows, float))))
    loops = [show(critical(n, data)) for n in (1, 2, 3)]
    return dict(pairs=pairs, equal=show(d), escape=show(escape), mimicked=show(mimicked),
                minimax=minimax, matrices=matrices, critical=loops, flags=flags)
