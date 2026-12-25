"""A spatial filter for the neutral leg and nearest-neighbour hopping of the pair."""
from decimal import Decimal as D, localcontext
from functools import lru_cache
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from . import model, precision as hp
from synthesis.consolidation.world.relational.reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("model.py", "precision.py", "test_stability.py",
                                 "stability-protocol.md", "stability-push.json",
                                 "../transport-protocol.md")]
# Resolve references to the original forecast before hashing it.
FILES = [p.resolve() for p in FILES]
CASES = {"light": (".2", ".98", "1"), "exchange": (".8", ".98", ".35"),
         "equal": (".5", ".995", "1"), "charge": (".2", ".98", ".25")}
PARTS = ["tests", *CASES, *(f"pitch-{j}" for j in range(2, 7)),
         *(f"grid-{i}-{j}" for i in range(3) for j in range(2))]


@lru_cache(None)
def constants(n=48):
    """Match the two edge moments. No pole or moving data enter here."""
    with localcontext() as ctx:
        ctx.prec = 52
        A, T = hp.coefficients(n)
        b1 = b2 = a1 = a2 = D(0)
        for t, w in hp.panels([D(0), hp.PI/2, hp.PI], n):
            s = hp.sine(t/2)
            u = s*s
            L = hp.symbol(t, 6)
            v2 = (1-u)*(1+u/2+3*u*u/8)**2
            curvature = -15*s**5/16
            ratio = 1+7*v2-3*L*curvature
            b = w*u**3/(16*hp.PI*L**5)
            b1 += b
            b2 += b*u**3
            a1 += b*ratio
            a2 += b*u**3*ratio
        alpha = T/(b1+(b1*b1-T*b2).sqrt())
        return alpha, A-2*alpha*a1+alpha**2*a2


class FilteredPair(model.Pair):
    """Reuse the scalar triangle. Both external vertices carry the neutral filter."""
    def __init__(self, m, binding, inv):
        super().__init__(m, binding, inv, 6)
        alpha, hop = map(float, constants())
        self.w = self.w*(1-alpha*np.sin(self.h*self.k/2)**6)**2
        a, b = self.bands(0.)
        self.lam = 1/np.sum(self.w*(1/a+1/b)/(2*((a+b)**2-self.M**2)))
        self.space = hop*self.h**4

    def coupling(self, p, lam=None):
        strength = self.lam if lam is None else lam
        return strength*(1-strength*self.space*super().link(p))

    def link(self, p):
        # The inherited current uses space * delta(link) = delta(1/lambda_P).
        k2 = super().link(p)
        return k2/(1-self.lam*self.space*k2)

    def energy(self, p, masses=None, lam=None):
        a, b = self.bands(p, masses)
        return sqrt(model.below((a+b)**2, self.w*(1/a+1/b)/2, 1/self.coupling(p, lam)))

    def derivatives(self, p, E, frozen=False):
        rates, speed = super().derivatives(p, E, frozen)
        k, v = model.band(p, self.h, 2)
        x = self.lam*self.space*k*k
        # The parent used the linear inverse coupling. Differentiate the
        # exact link and both powers of the rest strength instead.
        inverse_den = -rates[2]*self.lam**2
        speed += 2*self.space*k*v*((1-x)**-2-1)*inverse_den
        rates[2] *= (1-2*x)/(1-x)**2
        return rates, float(speed)

    def margin(self, p):
        a, b = self.bands(p)
        return float(1/self.coupling(p)-np.sum(self.w/(2*a*b*(a+b))))


def negative_pole(inv):
    pair = model.Pair(.2, .02, inv, 6, "both")
    a, b = pair.bands(0.)
    d, w = (a+b)**2, pair.w*(1/a+1/b)/2
    level = np.sum(w/(d-pair.M**2))
    def inverse(s):
        return np.sum(w/(d-s))-level-pair.time*(s-pair.M**2)
    def slope(s):
        return float(np.sum(w/(d-s)**2)-pair.time)
    root = brentq(inverse, -level/pair.time, 0.)
    return dict(root=root, slope=slope(root), physical_slope=slope(pair.M**2),
                zero=float(inverse(0.)), ratio=float(-root*pair.time/level),
                residual=float(inverse(root)))


def pitch(j):
    inv = 2**j
    old = negative_pole(inv)
    flags = []
    if not (old["root"] < 0 and old["zero"] < 0 and old["slope"] < 0 < old["physical_slope"]):
        flags.append("pole")
    if inv == 64 and not abs(old["ratio"]-1) < .001:
        flags.append("asymptote")
    pair = FilteredPair(.2, .02, inv)
    rows = []
    for Q in (0., .2, .5, 1.):
        ref = model.triangle(Q)
        for rest in (False, True):
            row = pair.current(Q, rest)
            row.update(rest=rest, Q=Q, target=ref, error=row["form"]-ref)
            if (not abs(row["ward"]) < 1e-9 or (Q == 0 and not abs(row["error"]) < 1e-10)
                    or (inv == 64 and not abs(row["error"]) < 1e-7)):
                flags.append([Q, rest, "current"])
            rows.append(row)
    return dict(inv=inv, old=old, currents=rows, flags=flags)


def scan(i, j):
    m, B = (.2, .5, .8)[i], (.005, .02)[j]
    records, flags = [], []
    alpha, hop = constants()
    if not (0 < alpha < 1 and hop > 0):
        flags.append("coefficient sign")
    for inv in (4, 8, 16, 32, 64):
        pair = FilteredPair(m, B, inv)
        momenta = np.linspace(0., pi*inv, 65)
        # Compare the bubble itself to the rest value, separately from the hop.
        bubbles = []
        for p in momenta:
            a, b = pair.bands(p)
            bubbles.append(float(np.sum(pair.w/(2*a*b*(a+b)))))
        states = [pair.state(p) for p in (.35, 1.)]
        row = dict(inv=inv, lam=float(pair.lam), edge=float(pair.coupling(pi*inv)),
                   margin=pair.margin(0.), bubbles=bubbles, excess=max(bubbles)-bubbles[0], states=states)
        if not (row["edge"] > 0 and row["margin"] > 0 and row["excess"] <= 1e-10):
            flags.append([inv, "positivity"])
        if any(not s["probe_error"] < 1e-7 for s in states):
            flags.append([inv, "rates"])
        records.append(row)
    return dict(m=m, B=B, readings=records, flags=flags)


def filtered_kernel(m, M, inv, p, n, alpha):
    # Use a fixed spectator for every impulse, including the two Breit legs.
    rows = hp.kernel(m, M, inv, 6, p, n, breit=True)
    for ((k, _), (f, w, a, b)) in zip(hp.zone(inv, n), rows, strict=True):
        g = 1-alpha*hp.sine(k/(2*inv))**6
        yield g*g*f, w, a, b


def level(m, M, inv, P, n, charge):
    alpha, hop = constants(n)
    rest = list(filtered_kernel(m, M, inv, D(0), n, alpha))
    moving = list(filtered_kernel(m, M, inv, P, n, alpha))
    base = sum(f/w for f, w, _, _ in rest)
    n0, x0, y0 = hp.moments(rest, m, D(0))
    k2 = (2*inv*hp.sine(P/(2*inv)))**2
    values = {}
    for key, x in (("filter", D(0)), ("hop", hop*k2/inv**4/base)):
        r = hp.pole(moving, base/(1-x), D(0))
        norm, dx, dy = hp.moments(moving, m, r)
        if charge:
            vertex = D(0)
            for (f, u, a, b), (_, v, c, _) in zip(moving[::2], moving[1::2]):
                w = f*2*a*b/(a+b)
                vertex += w*(a+c+2*b)/(b*(a+c)*(u-r)*(v-r))
            values[key] = vertex/norm
        else:
            ratio = n0/norm
            lam = ratio*(1-2*x)/(1-x)**2
            values[key] = [z*inv**4/(P*P) for z in (r, ratio*dx/x0-1, ratio*dy/y0-1, lam-1)]
    return values


def compare(case, n):
    m, M, P = map(D, CASES[case])
    alpha, hop = constants(n)
    A, T = hp.coefficients(n)
    N, Np, mixed, ff = hp.continuum(m, M, n)
    targets = [-hop/N, *(hop*(Np-N*z)/N**2 for z in mixed), hop*Np/N**2]
    grid = {}
    charge = case == "charge"
    for inv in hp.PITCHES:
        readings = level(m, M, inv, P, n, charge)
        if charge:
            readings = {k: (v-ff)*inv**4 for k, v in readings.items()}
        grid[str(inv)] = {k: str(v) if charge else list(map(str, v)) for k, v in readings.items()}
    tests_out = {}
    for key, values in readings.items():
        if charge:
            tests_out[key] = dict(value=str(values), target="0", scale=str(T*(1-ff)/N))
        else:
            for i, label in enumerate(("R", "m1", "m2", "lambda")):
                scale = A/N if i == 0 else A*Np/N**2
                tests_out[key+"-"+label] = dict(value=str(values[i]), scale=str(scale),
                                                 target=str(targets[i]) if key == "filter" else "0")
    return dict(n=n, alpha=str(alpha), hop=str(hop), levels=grid, tests=tests_out)


def series(case):
    flags = []
    with localcontext() as ctx:
        ctx.prec = 52
        coarse, fine = (compare(case, n) for n in hp.ORDERS)
        tol = D(".02") if case == "charge" else D(".01")
        for key, result in fine["tests"].items():
            value, target, scale = (D(result[t]) for t in ("value", "target", "scale"))
            change = abs(value-D(coarse["tests"][key]["value"]))/abs(scale)
            error = (value-target)/abs(scale)
            result.update(change=float(change), error=float(error))
            if change > tol/10:
                flags.append(key+" quadrature")
            if abs(error) > tol:
                flags.append(key+" forecast")
    return dict(inputs=CASES[case], coarse=coarse, fine=fine, flags=flags)


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_stability")
    if part in CASES:
        return series(part)
    if part.startswith("pitch-"):
        return pitch(int(part.split("-")[1]))
    return scan(*map(int, part.split("-")[1:]))


def review(rows):
    scans = [r for k, v in rows.items() if k.startswith("grid-") for r in v["readings"]]
    states = [s for row in scans for s in row["states"]]
    currents = [r for k, v in rows.items() if k.startswith("pitch-") for r in v["currents"]]
    count = sum(len(r["bubbles"]) for r in scans)
    tests_out = [v for k in CASES for v in rows[k]["fine"]["tests"].values()]
    return dict(count=count, states=len(states), currents=len(currents),
                min_coupling=min(r["edge"] for r in scans), min_margin=min(r["margin"] for r in scans),
                excess=max(r["excess"] for r in scans), perturbation=max(s["probe_error"] for s in states),
                old_ratio=rows["pitch-6"]["old"]["ratio"], ward=max(abs(r["ward"]) for r in currents),
                bare=max(abs(r["bare"]) for r in currents),
                form=max(abs(r["error"]) for r in rows["pitch-6"]["currents"]),
                quadrature=max(t["change"] for t in tests_out),
                flags=[] if (count, len(states), len(currents)) == (1950, 60, 40) else ["count"])


if __name__ == "__main__":
    run("emitter-stability", PARTS, FILES, evaluate, review)
