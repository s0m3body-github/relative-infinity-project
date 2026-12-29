"""Operate the two sign-conditioned programs then keep only the chosen reserve reading."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
import json

from ..lifetime.mark import RULES
from ..lifetime.cell import D, branch
from ..lifetime.forward import visible
from .line import HALF, ADMIT

BENEFIT = F(json.loads(Path(__file__).with_name("keepsign.json").read_text())
            ["results"]["a0"]["blank"])-HALF
MASS = 2*D


@lru_cache(None)
def channels(pulse, e, m):
    """Collapse programs with identical live reserve laws only after checking both wirings."""
    groups = {}
    if e <= 0:
        return {(): 0}
    for i, rule in enumerate(RULES):
        local = Counter()
        for op in rule:
            for x, y, a, b in branch(pulse, e, m, 14, *op):
                local[x, y, 0] += a
                local[x, y, 1] += b
        total = Counter()
        for k in (0, 1):
            direct = Counter()
            for op in rule:
                direct.update(visible(pulse, e, m, k, 14, op))
            if direct != Counter({(x,y): w for (x,y,t),w in local.items() if t == k and w}):
                raise ArithmeticError("wiring")
            total.update(direct)
        key = tuple(sorted(total.items()))
        groups.setdefault(key, i)
    return groups


def project(row, sensor):
    out = Counter()
    for (x, y), w in row:
        key = {"both": (x, y), "energy": x, "maintenance": y, "mute": 0}[sensor]
        out[key] += w
    return out


def options(group, sensor):
    rows = [(i, project(row, sensor)) for row, i in group.items()]
    for (i, a), (j, b) in combinations_with_replacement(rows, 2):
        sx, sy = sum(a.values()), sum(b.values())
        diff = sum(abs(a[k]-b[k]) for k in a.keys() | b.keys())
        yield sx+sy, diff, abs(sx-sy), (i, j)


def search(group, sensor, gain, endpoint=False):
    """When the independent endpoint survives, silence is a separate observable."""
    def value(pt):
        s, d, loss, _ = pt
        return s*gain.denominator + 2*d*gain.numerator if not endpoint else d+loss
    points = list(options(group, sensor))
    best = max(points, key=lambda x: (value(x), x[0], -x[2]))
    total, contrast, leak, pair = best
    scale = 2*MASS
    s, z, t = F(total, scale), F(contrast, scale), F(leak, scale)
    score = HALF+gain*(z+t) if endpoint else HALF*s+gain*z
    # Matched reserve replay keeps the live mass for each sign, removes its within-live evidence.
    replay = HALF+gain*2*t if endpoint else HALF*s+gain*t
    return dict(survival=s, contrast=z, selection=t, value=score, rules=pair, replay=replay)


def check(pulse, e, m, chosen, gain):
    """Use only the sign of the retained reserve likelihood for the actual late comparison."""
    i, j = chosen["rules"]
    groups = channels(pulse, e, m)
    inverse = {v: dict(k) for k, v in groups.items()}
    codes = {xy: int(inverse[i].get(xy, 0) < inverse[j].get(xy, 0))
             for xy in inverse[i].keys() | inverse[j].keys()}
    scores = []
    survival = []
    for sign, rule in enumerate((RULES[i], RULES[j])):
        mass = Counter()
        for k in (0, 1):
            for op in rule:
                mass.update(visible(pulse, e, m, k, 14, op))
        scores.append(sum((HALF+gain*(-1)**(sign ^ codes[key]))*n for key,n in mass.items())/MASS)
        survival.append(F(sum(mass.values()), MASS))
    if sum(scores)*HALF != chosen["value"] or sum(survival)*HALF != chosen["survival"]:
        raise ArithmeticError("local relay")
    return survival


def survey(pulse, e, m):
    group = channels(pulse, e, m)
    rows = list(options(group, "both"))
    best = max(x[0] for x in rows)
    keep = max(d for s,d,_,_ in rows if s == best)
    prices = [F(best-s, 2*(d-keep)) for s,d,_,_ in rows if s < best and d > keep]
    score = search(group, "both", BENEFIT)
    score["by_sign"] = check(pulse, e, m, score, BENEFIT)
    rare = search(group, "both", BENEFIT*ADMIT)
    paid = max(F(sum(w for _, w in row), MASS) for row in channels(pulse, e-1, m))
    survival = F(best, 2*MASS)
    return dict(joint=score, groups=len(group), energy=search(group, "energy", BENEFIT),
                maintenance=search(group, "maintenance", BENEFIT),
                mute=search(group, "mute", BENEFIT), balanced=F(keep, 2*MASS),
                price=min(prices, default=None), wait=survival*HALF, rare=rare,
                free=survival*(HALF+BENEFIT), paid=paid*(HALF+BENEFIT),
                external=search(group, "both", BENEFIT, True),
                birth=ADMIT*rare["value"])
