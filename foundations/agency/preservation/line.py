"""A common orientation at the two output ports, with independent raw histories."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import json
from pathlib import Path

from ..diagnosis.rates import LIVE, EVENT, HALF, FOUR, observation
from ..diagnosis.continuation import observations

ADMIT = EVENT*LIVE**4
BLANK = (F(1), F(1))


@lru_cache(None)
def worlds():
    data = json.loads((Path(__file__).parent.parent/"diagnosis/faultrates.json").read_text())
    return {k: tuple(map(F, d["world"])) for k, d in data["results"].items() if k.startswith("a")}


def joint(f, g, rho, bias=F(0)):
    """Enumerate both signs and the local registers. The decoder sees only the output pair."""
    result = []
    for left, right in zip(f, g):
        d = defaultdict(F)
        for s in (-1, 1):
            for z in (-1, 1):
                ticket = (1+s*bias)*(1+z*rho)*F(1, 4)
                for x in (-1, 1):
                    for y in (-1, 1):
                        d[x*s, y*s*z] += ticket*(1+x*left)*(1+y*right)/4
        if sum(d.values()) != 1:
            raise ArithmeticError("pair")
        result.append(d)
    return result


def residual(t, port):
    return sum(abs(sum((t[0][k]-t[1][k]) for k in t[0] if k[port] == value))
               for value in (1, -1))/2


def match(t):
    return sum(max(t[0][k], t[1][k]) for k in t[0])/2


def mean(raw, f):
    return tuple(sum(f(word)*pair[i] for word, pair in raw.items()) for i in range(2))


def levels(raw):
    """Thresholds in the likelihood ratio, including the two constants."""
    groups = defaultdict(lambda: [F(0), F(0)])
    for a, b in raw.values():
        groups[b/a][0] += a
        groups[b/a][1] += b
    x, y = BLANK
    yield x, y
    for v in sorted(groups):
        a, b = groups[v]
        x, y = x-2*a, y-2*b
        yield x, y


def payoff(f, g):
    return HALF + abs(f[1]*g[1]-f[0]*g[0])/4


def response(raw, g):
    return HALF + sum(abs(b*g[1]-a*g[0]) for a, b in raw.values())/4


def audit(world):
    a, d, r, u = world
    raw = observations(world)
    parity = mean(raw, lambda w: (-1)**w.count("D"))
    proposals = list(levels(raw))
    best, i, j = max((payoff(f, g), i, j) for i, f in enumerate(proposals)
                     for j, g in enumerate(proposals))
    flags = []
    for point, expect in zip(((a, d, r/2, u), (a/4, d, r, u)), parity):
        for preset in (False, True):
            yes, no = observation(point, FOUR, "D", preset=preset)
            if (yes-no)/ADMIT != expect:
                flags.append("raw")
    if best != max(response(raw, g) for g in proposals):
        flags.append("all responses")
    one = sum(max(p) for p in raw.values())/2
    if one != payoff(BLANK, parity):
        flags.append("one")
    for f, g in ((parity, parity), (BLANK, parity), (proposals[i], proposals[j])):
        for rho in (-1, F(0), F(7, 8), 1):
            t = joint(f, g, rho)
            if match(t) != HALF+abs(rho)*(payoff(f, g)-HALF):
                flags.append("contrast")
            if residual(t, 0) or residual(t, 1):
                flags.append("marginal")
        if match(joint(f, g, 1, 1)) < match(joint(f, g, 1)):
            flags.append("revealed sign")
    opposite = joint(BLANK, parity, -1)
    wrong = sum(opposite[int(x*y > 0)][x, y] for x, y in opposite[0])/2
    if wrong != 1-one:
        flags.append("reversal")
    return dict(flags=flags, means=parity, one=one, blank=match(joint(BLANK, parity, 1)),
                twice=match(joint(parity, parity, 1)), best_first=response(raw, parity),
                optimum=best, thresholds=[i, j], classes=len(proposals)-1,
                erased=match(joint(BLANK, parity, 0)), wrong=wrong,
                exposed=match(joint(parity, parity, 1, 1)),
                write_flip=match(joint(BLANK, parity, F(7, 8))),
                per_pair=ADMIT**2*(one-HALF))
