"""One flight, two meanings of the delay and a fixed charge aperture."""
import numpy as np
from simulator.present.field import reference
from .push import Trial, step, ledger, integrate, densities
from .duration import start
from .radar import fit
from .shape import witnessed
from .split import opposition

RADII = (8, 12, 16)


def centres(x, charge):
    out = []
    for r in RADII:
        within = abs(x) <= r
        q = charge[within]
        total = q.sum()
        out.append(float((x[within]*q).sum()/total) if total > 0 else None)
    return out


def check(z, sign):
    return opposition(dict(velocity=sign*z["velocity"] if z["velocity"] is not None else None,
                           matter=sign*z["matter"], error=z["error"],
                           core=[sign*p for p in z["core"]]))


def flight(kind, d, n):
    c = Trial(n, length=d, g=3.)
    _, prev, now = start(c, kind)
    prev, now = [tuple(np.pad(q, (64*n, 64*n)) for q in layer) for layer in (prev, now)]
    x = (np.arange(len(now[0]))-len(now[0])//2)/n
    initial = ledger(c, prev, now)
    threshold = reference(0., 1., .4)["threshold"]
    data, windows = [], {}
    first = int((d+112)*n)
    times = {first: "early", first+48: "ticks", first+48*n: "late"}
    for tick in range(1, max(times)+1):
        prev, now = now, step(c, prev, now)
        if first-32*n <= tick <= first+48 or tick >= first+16*n:
            data.extend(witnessed(prev[0], now[0], threshold, tick, n))
        if tick not in times:
            continue
        z = densities(c, prev, now)
        total = integrate(c, z)
        qx = centres(x, z["Q"])
        r = fit(data, tick/n-32, tick/n)
        centre = r["x"]+16*r["v"] if r else None
        core = [integrate(c, z, abs(x-centre) <= radius)["recoil"]
                for radius in RADII] if centre is not None else []
        report = dict(velocity=r["v"] if r else None, centre=centre, core=core,
                      matter=total["recoil"], beam=total["beam"], qx=qx,
                      error=total["P"]-initial["P"], energy=total["E"]-initial["E"],
                      charge=total["Q"]-initial["Q"], interaction=total["interaction"])
        report["opposes"] = check(report, 1 if kind == "plus" else -1)
        if tick > first:
            report["drift"] = [(b-a)*n/(tick-first) if a is not None and b is not None else None
                               for a, b in zip(windows["early"]["qx"], qx)]
        windows[times[tick]] = report
    return dict(n=n, d=d, kind=kind, **windows)
