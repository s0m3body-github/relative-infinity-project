"""An inverse diagnostic on the paper's theory panels only."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from . import walk as w


def printed(i):
    path = Path(__file__).with_name("walks.json")
    return json.loads(path.read_text())["results"][f"{i+1}-read"]["printed"]


def held():
    x = np.arange(23)-11
    return (abs(x[:, None]-x) % 3 == 0)


def distance(i, gamma, ref):
    z = np.asarray(ref["cells"])
    p = 100*gamma/w.CAP[i]
    return np.minimum(p-z, 0)+np.where(z == 99, 0., np.maximum(p-z-1, 0))


def compare(i, j, u, t, ref):
    gamma = w.walk(23, j, u, t)
    d = abs(distance(i, gamma, ref))
    return dict(j=j, u=u, t=t, jt=j*t*.001, ut=u*t*.001,
                held_bins=d[held()].max(), train_bins=d[~held()].max(),
                **w.compare(gamma, ref, w.CAP[i]))


def inverse(i, mode, ref):
    first, _, u, fit, t = w.SETTINGS[i]
    if mode == "ratio":
        return compare(i, fit, u*fit/first, t, ref)
    if mode == "printed":
        return compare(i, fit, u, t, ref)
    start = np.array([fit, u, t])
    if mode == "rounded":
        widths = np.array([.5, .5, .05])
    elif mode == "duration":
        widths = np.array([0., 0., .3])
    else:
        widths = np.array([.2*fit, .45*u, 0.])
    free = widths > 0

    def params(x):
        a = start.copy()
        a[free] += x*widths[free]
        return a

    def error(x):
        g = w.walk(23, *params(x))
        return distance(i, g, ref)[~held()]

    x = np.zeros(int(free.sum()))
    if mode == "alternative":
        x[1] = np.clip((fit/first-1)/.45, -.9, .9)
    result = least_squares(error, x, bounds=(-1., 1.), max_nfev=100, diff_step=1e-5)
    row = compare(i, *params(result.x), ref)
    row.update(status=int(result.status), calls=int(result.nfev),
               coordinates=result.x.tolist(), cost=float(result.cost))
    return row
