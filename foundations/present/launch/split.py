"""Separate radar drift, remnant momentum and total matter momentum."""
import numpy as np
from simulator.present.field import reference
from .push import Trial, step, ledger, integrate, densities
from .duration import start
from .radar import fit
from .shape import witnessed


def opposition(z):
    return (z["velocity"] is not None and z["velocity"] < 0 and
            z["matter"] > abs(z["error"]) and len(z["core"]) == 3 and max(z["core"]) < 0)


def resolve(d, n):
    c = Trial(n, length=d, g=3.)
    _, prev, now = start(c, "plus")
    prev, now = [tuple(np.pad(q, (64*n, 64*n)) for q in layer) for layer in (prev, now)]
    x = (np.arange(len(now[0]))-len(now[0])//2)/n
    initial = ledger(c, prev, now)
    threshold = reference(0., 1., .4)["threshold"]
    data, windows = [], []
    first = int((d+112)*n)
    for tick in range(1, first+48*n+1):
        prev, now = now, step(c, prev, now)
        if first-32*n <= tick <= first or tick >= first+16*n:
            data.extend(witnessed(prev[0], now[0], threshold, tick, n))
        if tick not in (first, first+48*n):
            continue
        r = fit(data, tick/n-32, tick/n)
        data = []
        z = densities(c, prev, now)
        total = integrate(c, z)
        centre = r["x"]+16*r["v"] if r else None
        core = [integrate(c, z, abs(x-centre) <= width)["recoil"]
                for width in (8, 12, 16)] if centre is not None else []
        record = dict(velocity=r["v"] if r else None, centre=centre,
                      rate=r["rate"] if r else None, width=r["width"] if r else None,
                      matter=total["recoil"], beam=total["beam"], core=core,
                      outside=[total["recoil"]-p for p in core],
                      error=total["P"]-initial["P"], energy=total["E"]-initial["E"],
                      charge=total["Q"]-initial["Q"], interaction=total["interaction"])
        windows.append(dict(**record, opposes=opposition(record)))
    return dict(n=n, d=d, early=windows[0], late=windows[1])
