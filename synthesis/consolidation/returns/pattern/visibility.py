"""Two fixed receivers, a prior-current forecast and linear Fourier controls."""
import sys
from fractions import Fraction
from math import atan, sin, sqrt, tan, tanh
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from ...shear.summarize import collect
from . import outgoing as o, phase_check
from .review import read

GRID = dict(resolution=["16", "32", "64", "128"])
WINDOWS = ((-12, 12), (4, 28))


def archive():
    return dict(code=sha(Path(__file__)), field=o.archive(),
                independent=sha(Path(phase_check.__file__)))


def aperture(q, velocity, radius):
    angle = q/4
    return 8*atan(tan(angle/2)*tanh(radius*sin(angle)/sqrt(1-velocity**2)))


def detectors(z, n):
    mid = z.shape[1]//2
    q, flux = [], []
    for left, right in WINDOWS:
        u, v = abs(z[:, mid+left*n:mid+right*n+1])**2
        y = u+v
        q.append((y.sum() - .5*(y[0]+y[-1]))/n)
        flux.append((u[0]-v[0]) - (u[-1]-v[-1]))
    return np.array([q, flux])*100/2.4


def forecast(value, slope, rate):
    """First zero in the next unit interval of value + rate*h + slope*h²/2."""
    if value == 0:
        return 0.
    return min((float(x.real) for x in np.roots([.5*slope, rate, value])
                if x.imag == 0 and 0 <= x.real <= 1), default=None)


def crossing(n):
    x = o.g.m.grid(n, 96)
    traces, errors = [], []
    for phase in (0, 16):
        z = o.start(x, n, 12, phase)
        o.advance(z, n, "0", 63*n, 16*n+1)
        trace = [detectors(z, n)]
        for tick in range(5*n):
            o.advance(z, n, "0", 1, 79*n+tick+1)
            trace.append(detectors(z, n))
        traces.append(trace)
        errors.append(float(np.sum(abs(z)**2)/n-2.4))
    a = np.array(traces)
    q, flux = (a[0]-a[1]).transpose(1, 0, 2)
    # All inputs end at 65. The signs in both windows are same minus opposite.
    h = 2*n
    rate = flux[h, 0]
    forecasts = {}
    for model, slope in (("constant", 0.), ("linear", rate-flux[n, 0])):
        root = forecast(q[h, 0], slope, rate)
        forecasts[model] = dict(time=None if root is None else 65+root,
                                target=float(q[h, 0]+.625*rate+.5*.625**2*slope))
    changes = np.flatnonzero(q[h:h+n, 0]*q[h+1:h+n+1, 0] <= 0)+h
    zeros = [float(63+(j+q[j, 0]/(q[j, 0]-q[j+1, 0]))/n)
             for j in changes if q[j, 0] != q[j+1, 0]]
    j = h+5*n//8
    for r in forecasts.values():
        r["target_error"] = float(r["target"]-q[j, 0])
        r["time_error"] = r["time"]-zeros[0] if r["time"] is not None and zeros else None
    integrated = np.cumsum((flux[1:]+flux[:-1])/(2*n), axis=0)
    return dict(target=a[:, j, 0, :].tolist(), difference=q[j].tolist(),
                common_error=(.5*abs(q[j])).tolist(), zeros=zeros, forecasts=forecasts,
                charge_error=errors, balance_error=np.max(abs(q[1:]-q[0]-integrated), axis=0).tolist(),
                trace=a[:, ::n//8].tolist(), endpoints=q[[0, -1]].tolist())


def orthogonal(row):
    _, a, b = row
    return np.array([-b, a])/np.hypot(a, b)


def pair(row, p):
    return (row[0]+(row[1:] @ p)*np.array([1., -1.])).tolist()


def linear(n):
    detect = phase_check.linear(n)
    first = detect(200)[:, 0]
    p = orthogonal(first)
    ref = np.array(read("verified-bits")["opposite_directions"][0])
    rows = {}
    for t in (200, 201, 400, 407.17, 600, 800):
        fields = detect(t)
        i = int(np.argmax(abs(p @ fields[1:])))
        r = fields[:, 0]
        rows[str(t)] = dict(coefficients=r.tolist(), fixed_pair=pair(r, ref), pair=pair(r, p),
                             best_centre=i/n, best_pair=pair(fields[:, i], p))
    archive_rows = np.array([[float(Fraction(v)) for v in row]
                             for row in read("circle-margin")["coefficients"]])
    diff = np.array([rows[str(t)]["coefficients"] for t in (200,400,600,800)])-archive_rows
    return dict(direction=p.tolist(), rows=rows,
                max_phase_difference=(abs(diff[:, 0])+np.linalg.norm(diff[:, 1:], axis=1)).tolist())


def run(resolution):
    n = int(resolution)
    return dict(parameters=dict(resolution=resolution), inputs=archive(),
                nonlinear=crossing(n), linear=linear(n))


def evaluate():
    source = archive()
    rows, hashes = collect("recurring-visibility-run", GRID, lambda r:r["inputs"] == source)
    profiles = {}
    for key, group in read("forecast")["groups"].items():
        profiles[key] = [dict(velocity=r["velocity"], Q=r["Q"],
                              Q32=aperture(r["Q"], r["velocity"], 32),
                              Q24=aperture(r["Q"], r["velocity"], 24))
                         for r in group["all_roots"]]
    return dict(inputs=hashes, archive=source, profiles=profiles, windows=WINDOWS,
                trace_axes=["same/opposite", "63 to 68 by 1/8", "reading/inward current", "window"],
                grids={k[0]:r for k,r in rows.items()})


if __name__ == "__main__":
    if len(sys.argv) == 1:
        evidence("summary", evaluate())
    else:
        evidence("reading", run(sys.argv[1]))
    verdict("diagnostic")
