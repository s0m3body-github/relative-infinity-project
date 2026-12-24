"""Two transported demand profiles sharing a local service opportunity."""
from functools import lru_cache
import json
from math import comb, factorial, fsum, prod, sqrt
from pathlib import Path

HERE = Path(__file__).parent
ROOT = HERE.parents[4]
RATES = json.loads((HERE.parent/"rates_results.json").read_bytes())
H = RATES["H"]
YEAR = 31557600
ORDERS = (1, 2, 4, 8)
DIRECTIONS = {"axis":(1.,0.,0.), "face":(1/sqrt(2),)*2+(0.,), "body":(1/sqrt(3),)*3}
MODES = tuple(format(i, "03b") for i in range(8))


def norm(k):
    return (2*k+1)*comb(2*k, k)/2**(2*k+1)


@lru_cache(maxsize=16384)
def axis(z, k):
    """J and z J' on one axis. Positive-term integral, no tail subtraction."""
    z = abs(z)
    w = 2-z
    if w <= 0:
        return 0., 0.
    values, terms = [], []
    for j in range(k+1):
        m = k+j
        beta = factorial(m)**2/factorial(2*m+1)
        v = norm(k)**2 * comb(k, j) * beta * (2*z)**(k-j) * w**(2*m+1)
        values.append(v)
        terms.append(v*((k-j)-(2*m+1)*z/w))
    return fsum(values), fsum(terms)


def geometry(mode, z, direction, k, a, u):
    if mode not in MODES or z < 0 or a <= 0 or k not in ORDERS:
        raise ValueError("invalid geometry")
    d, b, r = map(int, mode)
    c, width = a**(-3*r), a**b
    peak = u/(width**3*c)
    if not 0 <= peak <= 1:
        raise ValueError("inadmissible local demand")
    separation = tuple(z*a**d*x for x in DIRECTIONS[direction])
    return separation, width, c, u/norm(k)**3, peak


def state(mode, z, direction="axis", k=4, a=1., u=.25):
    separation, width, c, demand, peak = geometry(mode, z, direction, k, a, u)
    d, b, r = map(int, mode)
    j, dj = zip(*(axis(x/width, k) for x in separation))
    factor = demand/(2*c*width**3)
    loss = factor*prod(j)
    derivative = fsum(x*prod(j[:i]+j[i+1:]) for i,x in enumerate(dj))
    slope = (3*(b-r)*loss-(d-b)*factor*derivative)/(1-loss)
    return {"loss":loss, "yield":1-loss, "g":slope, "peak":peak,
            "supply_density":c, "volume_budget":a**(3-3*r)}


def observations():
    rows = RATES["clock"]["rows"]
    record = {}
    for key, name in (("matched", "matched"), ("era", "all, instrument and era")):
        row = rows[name]
        record[key] = dict(value=row["observed"], band=row["band"], se=row["se"])
    for key, transfer in (("cavity", 7.5), ("earlier", 8.2)):
        value, se = -1.6+transfer, 3.8
        record[key] = dict(value=value, band=[value-2*se,value+2*se], se=se)
    # Published magnitude sensitivity. Zero is the origin of the bound only.
    record["length"] = dict(value=0., band=[-28.,28.], se=None)
    return record


OBS = observations()


def signed(prediction, key):
    record = OBS[key]
    lo, hi = record["band"]
    return dict(prediction=prediction, residual=prediction-record["value"], inside=lo<=prediction<=hi)


def readouts(h, g, bits, stretch):
    cavity, optical, cs = map(int, bits)
    drift = ((cavity-cs)*g-stretch)*h*1.e21/YEAR
    clock = (optical-cs)*g*h*1.e17
    return {key:signed(clock if key in ("matched","era") else drift, key) for key in OBS}
