"""One actuator setting and two exposed copies of the same receiving body."""
from math import log, sqrt
from functools import lru_cache
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.sparse import diags
from .chain import Chain, ENERGY
from .uniform import Adaptive
from . import copies as c

f = c.f


@lru_cache(None)
def settings(n):
    source = Adaptive("local", "shared", 0, n, 16)
    source.design()
    source.steps = round(32*np.pi/source.theta)
    pulse = source.evolve("patch")
    return dict(spring=source.mean, angle=source.theta, steps=source.steps, force=pulse["factor"])


def launch(kind, variant, held, n):
    cal = settings(n)
    s = Chain(kind, variant, held, n, 16)
    s.L += diags(np.r_[cal["spring"]-s.spring, np.zeros(len(s.mode)-s.m)])
    s.theta, s.steps = cal["angle"], cal["steps"]
    # Retrieve the linear trajectory of a unit force, then apply only the
    # scale from the calibration source. Both work and energy are quadratic.
    row = s.evolve("patch", True)
    ratio = cal["force"]/row["factor"]
    for k in ("projection", "fraction", "drift", "factor"):
        del row[k]
    for k in ("interior", "exterior", "pulse", "precursor", "force"):
        row[k] *= ratio
    for k in ("work", "positive", "returned"):
        row[k] *= ratio**2
    row["ledger"] = (np.array(row["ledger"])*ratio**2).tolist()
    row["field"] = (np.array(row["field"])*ratio).tolist()
    return dict(**row, kind=kind, variant=variant, held=held, setting=cal)


def mechanical(row, mat, i, scale):
    u = np.asarray(row["field"])
    drive = (u[:, 0]/2-u[:, 1]/30)*f.c.GAIN/scale
    history = CubicSpline(np.arange(len(u))/8, drive)
    # Work in raw field units before normalizing by epsilon. Recoil's
    # displacement-normalized projections already divide by emitter mass.
    poles = mat["m"][2*i:2*i+2]
    shift = 7*mat["c"][2*i:2*i+2]*mat["c"][mat["held"]]
    mean = (shift[0]+shift[1])/sum(poles)
    beat = (shift[1]-shift[0])/(poles[1]-poles[0])
    integral = np.array([history.integrate(t, t+dt)/dt for t, dt in f.WINDOWS])
    return dict(mean=(integral@mean).tolist(), beat=(integral@beat).tolist(),
                modes=integral.tolist(), weights=mean.tolist(), splitting=beat.tolist())


def measure(row, i, order):
    mat = f.c.material(row["kind"], row["variant"], row["held"])
    pair, work, p = c.apparatus(row["kind"], i, order)
    gap = pair[1]["e"][0]-pair[0]["e"][0]
    scale = f.c.GAIN*sqrt(2*ENERGY*mat["mass"])/(64*f.c.zero(8, 96))
    def compare(field, rate, keep=False):
        a, b = c.responses(pair, field, scale, rate)
        rec = c.read(pair, p, a, b, detailed=False)
        if keep:
            diff = [{t: u[t]-v[t] for t in f.TIMES} for u, v in zip(a, b)]
            old = f.read(pair, diff, dict(ordinary=None, matched=f.axis(pair)), False)
            rec.update(ordinary=old["values"]["ordinary"], matched=old["values"]["matched"])
        return rec
    rec = compare(row, 8, True)
    common = np.array(row["field"])
    common[:, :, mat["mu"] != 0.] = 0.
    isolated = dict(row, field=common)
    restricted = compare(isolated, 8)
    base = mechanical(row, mat, i, scale)
    target = mechanical(isolated, mat, i, scale)["mean"]
    trial = c.shots(rec, gap, scale)
    # Ideal leading-order estimate for at least one dark event. Also retain
    # the expected count under a phase-only signal at the same sample size.
    odd = trial["odd"]
    trials = log(20)/odd if odd > 0 else None
    clock = scale**2*rec["dark"]["111"]["clock"]
    return dict(**rec, gap=gap, scale=scale, shots=trial, mechanical=base, common=restricted["joint"],
                common_mean=target, common_error=max(abs(np.subtract(restricted["joint"], target))),
                half=compare(row, 4)["joint"], unbind=sum(s["energy"]-s["mass"] for s in work),
                dark_trials=trials, pure_clock=clock, pure_count=clock*trials if trials else None)
