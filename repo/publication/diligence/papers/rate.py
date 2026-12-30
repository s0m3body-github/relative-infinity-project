"""Resource screen for three independent links and the flag game in readout.py."""
from functools import lru_cache, reduce
from itertools import product
import json
from math import exp, expm1, pi, sin, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import binom
from . import flags, readout

SITES = "ABCD"
PAIR_PER_HOUR = 245/220
YEAR_HOURS = 365*24


def capacity(speed, age, yield_fraction=1.):
    """Trials/hour. Start a cutoff (seconds) at the first link, restart all on expiry."""
    if speed <= 0 or (age is not None and age < 0) or not 0 <= yield_fraction <= 1:
        raise ValueError("invalid link, cutoff or preparation yield")
    p = 1. if age is None else -expm1(-speed*age/3600)
    return yield_fraction*speed*p*p/(1/3+p+p*p/2)


def integrate(speed, age):
    """Separate renewal calculation by ordered second and third arrivals."""
    limit = min(60., speed*age/3600)
    success = quad(lambda t: 2*exp(-2*t)*(-expm1(t-limit)), 0, limit)[0]
    # Time after first arrival until second or expiry, then third or expiry.
    wait = quad(lambda t: exp(-2*t), 0, limit)[0]+success
    return speed*success/(1/3+wait)


def rates():
    return [dict(link_per_hour=speed, cutoff_seconds=age, trials_hour=capacity(speed, age),
                 days_30000=30_000/(24*capacity(speed, age)),
                 links_hour_for_year=brentq(lambda x: capacity(x, age)*YEAR_HOURS-30_000,
                                            .001, 1.e6))
            for speed in (PAIR_PER_HOUR, 3600.) for age in (1, 60, 3600, None)]


def channels(hub, fidelity, errors):
    """The hub keeps one cluster qubit. Each remaining qubit is teleported."""
    kinds = iter(errors)
    for site in SITES:
        if site == hub:
            yield {"I": 1.}
            continue
        axis = next(kinds)
        faults = "XYZ" if axis == "-" else axis
        yield {"I": fidelity, **{x: (1-fidelity)/len(faults) for x in faults}}


def score(hub, fidelity, errors="---", read=1.):
    def shrink(channel):
        def factor(op):
            return (2*read-1)*(2*(channel["I"]+channel.get(op, 0))-1)
        return factor("Z"), factor("X")
    (az, ax), (bz, bx), (cz, cx), (dz, dx) = map(shrink, channels(hub, fidelity, errors))
    return sqrt(2)*(az*bz+ax*bx*dz)+2*(cz*dz+az*cx*dx)


@lru_cache(None)
def operator():
    eye, z = np.eye(2), np.diag([1., -1.])
    x = np.fliplr(eye)
    dev = [(z, x), ((z+x)/sqrt(2), (z-x)/sqrt(2)), (z, x), (z, x)]
    a, b, c, d = [tuple(reduce(np.kron, [op if j == i else eye for j in range(4)])
                         for op in station) for i, station in enumerate(dev)]
    return a[0]@(b[0]+b[1])+a[1]@d[0]@(b[0]-b[1])+2*(c[0]@d[0]+a[0]@c[1]@d[1])


@lru_cache(None)
def damaged(errors):
    """Check signs by acting on amplitudes before applying the six-term operator."""
    x, z = np.fliplr(np.eye(2)), np.diag([1., -1.])
    ops = dict(I=np.eye(2), X=x, Z=z, Y=1j*x@z)
    psi = np.zeros(16)
    psi[[0, 3, 12, 15]] = [.5, .5, .5, -.5]
    state = reduce(np.kron, [ops[k] for k in errors]) @ psi
    return float(np.vdot(state, operator()@state).real)


def direct(hub, fidelity, errors):
    ch = tuple(channels(hub, fidelity, errors))
    return sum(float(np.prod([p[k] for k, p in zip(keys, ch)]))*damaged(keys)
               for keys in product(*ch))


def win(t, e):
    """Equal independent flags at every station, C penalty, arbitrary signal moments."""
    return .8+e**2*(e*t-6-8*(1-e))/20


def links(hub):
    extreme = {"".join(k): score(hub, .92, k) for k in product("XYZ", repeat=3)}
    return dict(hub=hub, isotropic=score(hub, .92),
                low=min(extreme.values()), high=max(extreme.values()),
                high_axis=max(extreme, key=extreme.get),
                critical_f={str(e): brentq(lambda f: win(score(hub, f), e)-.8, .75, 1.)
                            for e in (1., .99)},
                read_only={str(read): score(hub, 1, read=read) for read in (.963, .971, .99)},
                residual=max(abs(direct(hub, .92, key)-value) for key, value in extreme.items()))


def geometry(m, radius_m=1300):
    # Sufficient Appendix E square construction. This is not a detector-time certificate.
    slack = (2-sqrt(2)-sqrt(2)*sin(pi/m))*radius_m*1e6/299792458
    return dict(rotations=m, radius_m=radius_m, slack_us=slack)


def all_rotations(p, m=8):
    """Require every orientation to reject. Union bound the chance of any miss."""
    for power in range(2, 11):
        for factor in (1, 2, 3, 5, 8):
            n = factor*10**power
            k = 1+int(binom.isf(.05, n, .8))
            size = float(binom.sf(k-1, n, .8))
            lower = 1-m*float(binom.cdf(k-1, n, p))
            if lower >= .8 and size <= .05:
                return dict(per_orientation=n, total=n*m, reject_each=k, power_floor=lower,
                            size_cap=size, per_hour_one_year=n*m/YEAR_HOURS)
    raise ArithmeticError("grid exhausted")


def screen():
    out = []
    for v in (.90, .91, .92, .95):
        row = readout.design(v, [.99]*4)["flags"]
        out.append(dict(visibility=v, win=row["win"], single=row["forecast"],
                        signal=flags.floor(v, [.99]*4), all=all_rotations(row["win"])))
    return out


def optical():
    return [dict(efficiencies=eff, standard=flags.floor(1., eff),
                 tilted_win=readout.design(1., eff)["tilt"]["win"])
            for eff in ([.82]*4, [1, .82, .82, 1], [.99, .82, .99, .99])]


PARTS = ("rates", *SITES, "screen", "geometry", "optical")


def probe(key):
    if key in SITES:
        return links(key)
    if key == "geometry":
        return [geometry(m) for m in (7, 8, 12, 16, 32)]
    return {"rates": rates, "screen": screen, "optical": optical}[key]()


if __name__ == "__main__":
    print(json.dumps({k: probe(k) for k in PARTS}, indent=2))
