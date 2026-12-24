"""Cross-predict measured storage curves, with identical elapsed times."""
from itertools import product
import numpy as np
from .records import table, residual


def series(drive, pulse, axes):
    values, widths = [], []
    grid = None
    for axis, sign in product(axes, ("", "-")):
        rows = table(f"memory_decay_{drive}_{pulse}_{sign}{axis}")
        rows.sort(key=lambda r: int(r["LDE attempts"]))
        x = np.array([int(r["LDE attempts"]) for r in rows])
        times = np.array([float(r["times (us)"]) for r in rows])
        if not np.allclose(times, 1100+4.936*x, atol=.01):
            raise ValueError("unmatched exposure")
        if grid is not None and not np.array_equal(grid, x):
            raise ValueError("unmatched attempt counts")
        grid = x
        values.append([float(r["bvl"]) for r in rows])
        widths.append([float(r["bvl_e"]) for r in rows])
    return grid, np.array(values), np.array(widths)


def curves(x, law, steps):
    if law=="constant":
        return np.ones((1,len(x))), np.array([0.]), np.array([0.])
    scales = np.geomspace(80, 100000, steps)
    shapes = np.array([1.]) if law=="exp" else np.linspace(.25, 3.25, steps)
    a, b = [v.ravel() for v in np.meshgrid(scales, shapes)]
    return np.exp(-(x[None, :]/a[:,None])**b[:,None]), a, b


def fit(bank, y, error):
    # Profile one bounded amplitude analytically for every scale and exponent.
    curves_, a, b = bank
    w = 1/error**2
    length = curves_**2 @ w
    best, params = [], []
    for group in range(0,len(y),96):
        cross = (y[group:group+96]*w) @ curves_.T
        coef = np.clip(cross/length, 0, 1)
        ix = np.argmax(coef*(2*cross-coef*length), axis=1)
        height = coef[np.arange(len(ix)), ix]
        best.append(height[:,None]*curves_[ix])
        params.append(np.column_stack((height,a[ix],b[ix])))
    return np.concatenate(best), np.concatenate(params)


def pooled(drive, pulse, axes, shared):
    x, y, u = series(drive,pulse,axes)
    # Sensitivity to shared calibration within a delay, between input states.
    var = (1-shared)*np.sum(u**2,axis=0)+shared*np.sum(u,axis=0)**2
    return x, y.mean(axis=0), np.sqrt(var)/len(y)


def audit(drive, pulse, axes, shared, steps, draws=2048):
    target = "woL" if drive=="wL" else "wL"
    x, y, u = pooled(drive, pulse, axes, shared)
    t, z, s = pooled(target, pulse, axes, shared)
    if not np.array_equal(t,x):
        raise ValueError("different waits")
    rng = np.random.default_rng(4137)
    observed = np.vstack([y, rng.normal(y,u,size=(draws,len(y)))])
    rows = {}
    for law in ("constant","exp","stretch"):
        pred, par = fit(curves(x,law,steps), observed, u)
        diff = (pred[0]-z)/s
        # The bands below propagate calibration only. Never train on the target.
        lo, hi = np.quantile(pred[1:], [.025,.975], axis=0)
        rows[law] = dict(params=par[0].tolist(), fitted=pred[0].tolist(),
                         training_rms=float(np.mean(((pred[0]-y)/u)**2)**.5),
                         held_rms=float(np.mean(diff**2)**.5),
                         outside_with_calibration=[int(x[i]) for i in range(len(x))
                                                   if lo[i]>z[i]+2*s[i] or hi[i]<z[i]-2*s[i]],
                         bands=[lo.tolist(),hi.tolist()],
                         readings=[residual(p,(q,w)) for p,q,w in zip(pred[0],z,s)])
    return dict(counts=x.tolist(), train=drive, target=target, draws=draws,
                measured_delta=(z-y).tolist(), reports=rows)
