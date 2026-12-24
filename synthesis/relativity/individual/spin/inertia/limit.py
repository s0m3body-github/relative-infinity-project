"""Independent shell inertia and continuous timing bounds with arbitrary companion phase."""

from fractions import Fraction as F
import csv
import io
import json
from math import isqrt
from pathlib import Path
import sys
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from ..heating import cover as c
from ..heating.energy import I, U, r, m, previous
from .. import separation as s

HERE = Path(__file__).parent
OBS = r.c.orbits.HERE / "data"
REPLAY = c.HERE / "replay.json"
SOURCES = {
    **c.SOURCES,
    **{p.name: sha(p) for p in (HERE/"limit.py", HERE/"protocol.md", HERE/"test_limit.py",
                               OBS/"mesa-models.csv", *sorted(OBS.glob("mesa-*.csv")))},
}
K1 = r.c.orbits.load("577")[0]
K2 = r.c.orbits.load("secondary")[0]
CAP = I(1 + F(2, 10**11)).b
SPAN = m.frequency("577")
N = 1024
STRIPS = dict(strip=list(range(32)))
TILES = dict(tile=list(range(64)))
LEVELS = (16, 32, 64, 128, 256)
RULES = {
    "profile": (F(K1), F(K2)),
    "shell": (F("0.07"), F("0.205")),
    "carbon": (F("0.07"), F("0.18")),
    "cool": (F("0.14"), F("0.18")),
    "uniform": (F("0.07"), F(2, 5)),
    "surface": (F("0.07"), F(2, 3)),
    "legacy": (F(1, 5), F(1, 5)),
}
FACTORS = {key: (I(x).b, I(y).b) for key, (x, y) in RULES.items()}


def shells(rows, pad):
    inner = outer = 0
    m0 = r0 = F(0)
    for mass, radius in rows:
        if mass < m0 or radius <= r0:
            raise ValueError("unsorted faces")
        inner += max(0, mass - m0 - 2*pad) * max(0, r0-pad)**2
        outer += (mass - m0 + 2*pad) * (radius+pad)**2
        m0, r0 = mass, radius
    return (2*inner / (3*(m0+pad)*(r0+pad)**2),
            2*outer / (3*(m0-pad)*(r0-pad)**2))


def profiles():
    result = {}
    for key in ("577", "581", "582"):
        with (OBS / ("mesa-" + key + ".csv")).open() as f:
            rows = [(F(z["mass_solar"]), F(z["face_radius_solar"])) for z in csv.DictReader(f)]
        lo, hi = shells(rows, F(1, 10**11))
        k = r.c.orbits.load(key)[0]
        if not (lo < F(k) < hi) or (key == "577" and hi > F("0.07")):
            raise ArithmeticError(("inertia", key, float(lo), k, float(hi)))
        result[key] = dict(zones=len(rows), lower=float(lo), upper=float(hi), archived=k,
                           exact=[str(lo), str(hi)])
    return result


def feedback(x, y, a, h):
    fac = s.mass_terms(x, y)[3] * 5
    return fac*a*a/y, fac*h*h/x


def point(state, k1, k2, frozen=None):
    v = r.enclose(state, 0, F(0))
    p = c.e.spectrum(v) if frozen is None else I.raw(*frozen)
    G = -v["reference"]
    a, b = feedback(*[v[t] for t in ("m1", "m2", "r1", "r2")])
    f = a*F(str(k1) if k1 == 0.2 else k1) + b*F(str(k2) if k2 == 0.2 else k2)
    result = c.e.assess(G, G/(1-f), p)
    result.update(feedback=float(f.high), ratio=float((p/(1-f)).high))
    return result


def replay():
    raw = json.loads(REPLAY.read_bytes())
    totals = {key: dict(pass_count=0, lost=0, uncertain=0) for key in c.e.GOALS}
    rows = {}
    for key, entry in raw["details"].items():
        goal = key.split("/")[3]
        p = entry["modes"]["power96"]
        hot = point(entry["state"], K1, K2, p)
        old = point(entry["state"], 0.2, 0.2, p)
        if old["passes"] != entry["modes"]["passes"]:
            raise ArithmeticError(("old gates", key))
        match = hot["passes"][goal]
        totals[goal][{True:"pass_count", False:"lost", None:"uncertain"}[match]] += 1
        rows[key] = dict(old=old["passes"], new=hot["passes"], gap=hot["gap"],
                         feedback=hot["feedback"], ratio=hot["ratio"])
    if len(rows) != 120:
        raise ArithmeticError("missing optical states")
    return dict(counts=totals, rows=rows)


def knot(i):
    return SPAN.a + (SPAN.b-SPAN.a)*i//N


def knots(strip):
    _, periods, weights, _ = r.c.orbits.load("577")
    rows = {}
    for j in range(strip, N+1, 32):
        t = knot(j)
        x, y = c.e.phasors(I.raw(t, t), "577")
        v = r.c.response.port(t/U, periods, weights)
        if abs(complex(float(x.low),float(y.low)) - v) > 2e-11:
            raise ArithmeticError("spectral sum")
        rows[str(j)] = [max(-x.a, x.b), max(-y.a, y.b)]
    return rows


def assemble():
    rows, ids = collect("j0651-inertia-nodes", STRIPS, lambda q: q["sources"] == SOURCES)
    data = [rows[j % 32,]["row"][str(j)] for j in range(N+1)]
    totals = {}
    for name in ("577", "secondary"):
        weights = r.c.orbits.load(name)[2]
        total = sum(map(F, weights))
        if min(weights) < 0 or abs(total - 1) > F(2,10**11):
            raise ArithmeticError("mode normalization")
        totals[name] = dict(modes=len(weights), total=str(total))
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_limit")
    log = io.StringIO()
    run = unittest.TextTestRunner(stream=log).run(suite)
    if not run.wasSuccessful():
        raise ValueError(log.getvalue())
    return dict(data=data, inputs=ids, moment=c.moment(0), modes=totals,
                profiles=profiles(), tests=run.testsRun, replay=replay())


def upper_root(value):
    floor = isqrt(value)
    return floor + int(floor*floor < value)


def power(alpha, rect):
    # All quantities inside the square root are on the U^2 scale.
    x, y = rect
    size = max(upper_root((3*U*U + a*x)**2 + (a*y)**2) + (U-a)*CAP
               for a in (alpha.a, alpha.b))
    return -((-size*size)//(16*U**3))


def ratio(p, f):
    if not (0 < f < U and 0 < p):
        raise ArithmeticError("invalid feedback or power")
    return -((-p*U)//(U-f))


def required(p, companion, lever):
    return max(0, (U-p-companion)*U//lever)


def component(x, a, n, data, moment):
    v = s.angle(x, a, "577")/s.TIMES["577"]
    if v.a < SPAN.a or v.b > SPAN.b:
        raise ValueError("frequency range")
    count = 4*n
    stride = N//count
    width = SPAN.b - SPAN.a
    start = (v.a - SPAN.a)*count//width
    stop = min(count, (v.b - SPAN.a)*count//width + 1)
    if not knot(start*stride) <= v.a <= v.b <= knot(stop*stride):
        raise ArithmeticError("panel coverage")
    step = -((-width)//count)
    pad = -((-moment * step**2)//(8*U**2))
    knots = data[start*stride:stop*stride+1:stride]
    return (max(q[0] for q in knots)+pad, max(q[1] for q in knots)+pad)


def blank():
    return dict(count=0, ratios=dict.fromkeys(RULES, 0),
                minimum_primary=U, minimum_secondary=U, max_power=0)


def merge(base, add):
    base["count"] += add["count"]
    for k in RULES:
        base["ratios"][k] = max(base["ratios"][k], add["ratios"][k])
    for key in ("minimum_primary","minimum_secondary"):
        base[key] = min(base[key],add[key])
    base["max_power"] = max(base["max_power"],add["max_power"])


def tile(n, index, table):
    full, cut = blank(), blank()
    i, j = divmod(index, 8)
    width = n//8
    xs = s.cells(0,n,i*width,(i+1)*width)
    ys = s.cells(1,n,j*width,(j+1)*width)
    radii = s.cells(2,n)
    squares = [(a*a).b for a in radii]
    for x in xs:
        signals = [component(x, a, n, table["data"], table["moment"]) for a in radii]
        for y in ys:
            block = blank()
            _, speed, fac, alpha = c.orbit(x,y)
            possible = not (speed.high < F("606.9") or speed.low > F("626.9"))
            c1 = (5*fac/y).b
            b = (5*fac*m.H*m.H/x).b
            second = {k: -((-b*v)//U) for k,(_,v) in FACTORS.items()}
            for rect, sq in zip(signals, squares, strict=True):
                a = -((-c1*sq)//U)
                p = power(alpha, rect)
                block["count"] += 1
                block["max_power"] = max(block["max_power"],p)
                block["minimum_primary"] = min(block["minimum_primary"],
                                               required(p,second["shell"],a))
                top_a = -((-FACTORS["shell"][0]*a)//U)
                block["minimum_secondary"] = min(block["minimum_secondary"],
                                                 required(p,top_a,b))
                for k, (v,_) in FACTORS.items():
                    f = -((-a*v)//U) + second[k]
                    block["ratios"][k] = max(block["ratios"][k],ratio(p,f))
            merge(full,block)
            if possible:
                merge(cut,block)
    if full["count"] != n**3//64:
        raise ArithmeticError("tile count")
    return dict(full=full, velocity=cut)


def evaluate(index):
    rows, ids = collect("j0651-inertia-calibration", {}, lambda q: q["sources"] == SOURCES)
    tab = rows[()]["row"]
    return dict(calibration=ids, levels={str(n):tile(n,index,tab) for n in LEVELS},
                profiles=tab["profiles"], tests=tab["tests"], modes=tab["modes"],
                counts=tab["replay"]["counts"])


def score():
    rows, ids = collect("j0651-inertia-cells", TILES, lambda q: q["sources"] == SOURCES)
    meta = rows[(0,)]["row"]
    out = {}
    for n in LEVELS:
        level = {}
        for key in ("full","velocity"):
            a = blank()
            for item in rows.values():
                if item["row"]["calibration"] != meta["calibration"]:
                    raise ArithmeticError("mixed calibration")
                merge(a, item["row"]["levels"][str(n)][key])
            if not (0 < a["count"] <= n**3) or (key == "full" and a["count"] != n**3):
                raise ArithmeticError("cell count")
            level[key] = dict(bounds96=a, minimum_primary=a["minimum_primary"]/U,
                              minimum_secondary=a["minimum_secondary"]/U,
                              max_power=a["max_power"]/U,
                              ratio={k:v/U for k,v in a["ratios"].items()},
                              half_width={k:(U-v)/(U+v) for k,v in a["ratios"].items()})
        out[str(n)] = level
    return dict(inputs=ids, sources=SOURCES, levels=out, unit=U,
                **{k:v for k,v in meta.items() if k != "levels"})


if __name__ == "__main__":
    action, *params = sys.argv[1:]
    if action == "score":
        evidence("summary", score())
    else:
        par = {}
        if action == "nodes":
            par = dict(strip=int(params[0]))
            row = knots(**par)
        elif action == "calibration":
            row = assemble()
        elif action == "cells":
            par = dict(tile=int(params[0]))
            row = evaluate(par["tile"])
        else:
            raise ValueError(action)
        evidence("reading", dict(parameters=par, sources=SOURCES, row=row))
    verdict("diagnostic")
