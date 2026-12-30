"""Randomized parity games with no coincidence selection. ABCD count erasures."""
import json
from itertools import product
import numpy as np
from scipy.stats import binom
from . import bancal, loss


def assign_b(table):
    p = table.copy()
    p[..., 0, :, :] += p[..., 2, :, :]
    p[..., 2, :, :] = 0
    return p


def win(p, fair=False):
    """Sum over three distinct experiments using only the two actual triples."""
    result = 0.
    for y, z in bancal.bits(2):
        abd = p[1-z, y, 0, z].sum(axis=2)
        acd = p[1-z, 0, z, z].sum(axis=1)
        late = p[1, 0, z, 1].sum(axis=1)
        for key in product(range(3), repeat=3):
            a, s, d = [(1, -1, 0)[k] for k in key]
            x = a*s if z else (-1)**y*a*s*d
            yterm = a*s*d if z else s*d
            if fair:
                result += (abd[key]*(1+x)+acd[key]*(1+yterm))/16
                continue
            g = abs(a*d)
            f = abs(s*d)*(a == 0) if z else abs(s*a)*(d == 0)
            outcomes = (.5*(1+g*x), 1+.5*(g*(yterm-1)-f), 1-f-.5*g)
            if set(outcomes)-{0., .5, 1.}:
                raise ArithmeticError(outcomes)
            result += (2*abd[key]*outcomes[0]+2*acd[key]*outcomes[1]
                       +late[key]*outcomes[2])/20
    return float(result)


def prediction(v, rates):
    a, b, c, d = rates
    h = np.hypot(1., max(0., 2*b-1))
    return .8+(a*d*(v*(h/2+c)-1.5)-c*(a*(1-d)+d*(1-a)))/5


def forecast(null, actual):
    """First sufficient *grid* sample, one configuration, one prespecified test."""
    if actual <= null+1e-14:
        return None
    for j in range(2, 10):
        for factor in (1, 2, 3, 5, 8):
            n = factor*10**j
            k = 1+int(binom.isf(.05, n, null))
            size = binom.sf(k-1, n, null)
            power = binom.sf(k-1, n, actual)
            if not size <= .05 < binom.sf(k-2, n, null):
                raise ArithmeticError("invalid cutoff")
            if power >= .8:
                return dict(trials=n, reject=k, size=float(size), power=float(power))
    return None


CASES = {
    "ideal": [(v, [1]*4) for v in (.8, .9, .95, 1.)],
    "common": [(v, [e]*4) for v in (.9, .95, 1.) for e in (.95, .975, .99)],
    "one": [(v, [1, b, 1, 1]) for v in (.95, .99, 1.) for b in (.51, .6, .7, .8)],
    "emission": [(1., [1]*4, supply) for supply in (.5, .1, .01, .001)],
}


def design(v, rates, supply=1.):
    # A missing entire emission gives three erasures and has to be scored.
    empty = loss.erased(loss.source(0), [0]*4)
    def trial(u):
        return supply*loss.erased(loss.source(u, v), rates)+(1-supply)*empty
    standard = trial(0.)
    tilted = assign_b(trial(loss.tilt(rates[1])))
    row = dict(visibility=v, efficiencies=rates, supply=supply)
    for name, null, actual in [("fair", .875, win(standard, fair=True)),
                               ("flags", .8, win(standard)), ("tilt", .8, win(tilted))]:
        row[name] = dict(win=actual, forecast=forecast(null, actual))
    row["error"] = abs(row["tilt"]["win"]-(.8+supply*(prediction(v, rates)-.8)))
    return row


if __name__ == "__main__":
    for key, cases in CASES.items():
        print(json.dumps({key: [design(*case) for case in cases]}))
