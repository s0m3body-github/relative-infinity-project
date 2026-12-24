"""One static clock and ruler used for matter, a distant signal and a critical ray."""
import csv
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

DATA = Path(__file__).with_name("data")
PARTS = {"one":(1.,), "two":(.5,.5), "four":(.25,)*4, "unequal":(.75,.25)}
CLOCKS = (*PARTS, "limit", "checks")
RULERS = ("inverse", "harmonic")


def field(clock, ruler, u):
    """f, h, -d log f/du, d log h/du. Signed u is allowed near zero for checks."""
    u = np.asarray(u, dtype=float)
    if not np.all(np.isfinite(u)) or np.any(abs(u) >= 2):
        raise ValueError("outside the common regular domain")
    if clock == "limit":
        f, a = np.exp(-u), 1.
    elif clock == "checks":
        f, a = (1-u/2)**2, 1/(1-u/2)
    else:
        f, a = 1., 0.
        for weight in PARTS[clock]:
            x = weight*u/2
            f = f*((1-x)/(1+x))
            a = a+weight/(1-x*x)
    if ruler == "inverse":
        return f, 1/f, a, a
    if ruler == "harmonic":
        return f, (1+u/2)**2, a, 1/(1+u/2)
    raise ValueError(ruler)


def beta(clock):
    if clock not in CLOCKS:
        raise ValueError(clock)
    return .75 if clock == "checks" else 1.


def critical(clock, ruler):
    def slope(u):
        _,_,a,b = field(clock, ruler, u)
        return u*(a+b)-1.
    u = brentq(slope,0.,1.5,xtol=5e-15)
    f,h,_,_ = field(clock,ruler,u)
    return float(u),float(h/(u*f))


def summary(clock, ruler):
    u,impact = critical(clock,ruler)
    delta = impact/(3*math.sqrt(3))-1
    with (DATA/"sgra.csv").open() as stream:
        default = {r["prior"]:float(r["credible68_low"]) <= delta <= float(r["credible68_high"])
                   for r in csv.DictReader(stream)}
    with (DATA/"shadow_variants.csv").open() as stream:
        others = {}
        for r in csv.DictReader(stream):
            name = "/".join(r[k] for k in ("reconstruction","prior","emission_calibration"))
            middle = float(r["mean"])
            others[name] = middle-float(r["minus68"]) <= delta <= middle+float(r["plus68"])
    if len(others)!=22 or set(default)!={"VLTI","Keck"}:
        raise ValueError("incomplete set of image analyses")
    residual = beta(clock)-1-(-2.7e-5)
    return dict(clock=clock,ruler=ruler,beta=beta(clock),mercury_signed_beta=residual,
                mercury_within_two=abs(residual)<=2*3.9e-5,critical_u=u,impact=impact,
                fractional_excess=delta,default=default,alternates=others,
                inside_24=sum(default.values())+sum(others.values()))
