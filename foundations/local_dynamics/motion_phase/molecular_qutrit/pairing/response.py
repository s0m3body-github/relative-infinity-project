"""Average each pulse and detector response inside pairs of frequency bins."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ndtr, ndtri
from .. import records
from ..broadening import controls, forecast, line, pulses, thermal
from ..broadening.study import TIMINGS

MODES = ("window", "central", "line", "window-late", "central-late")
ACTIVE = [a for a, _ in controls.ANALYZERS.values()] * 3 + [1] * 5 + [0] * 5
SCHEDULES = [(clock + "-" + str(t), clock, t) for clock, t in TIMINGS]
CONTROLS = [s + "/" + k for s in records.STATES[:3] for k in controls.ANALYZERS]
TARGETS = [r + "/" + s for r in ("A", "B") for s in records.STATES]


def grid(n, order, mean, width, origin, active):
    # Equal masses of a Gaussian truncated to seven standard deviations.
    lo, hi = ndtr(-7.0), ndtr(7.0)
    edges = ndtri(np.linspace(lo, hi, n + 1))
    edges[[0, -1]] = [-7.0, 7.0]
    car = -mean / width
    selected = np.searchsorted(edges, car, side="right") - 1
    nodes, weights, point, offsets = [], [], [], []
    x, w = leggauss(order)
    for i, (l, h) in enumerate(zip(edges[:-1], edges[1:])):
        offsets.append(len(nodes))
        cuts = np.linspace(l, h, int(np.ceil((h - l) / 0.20)) + 1)
        z = (cuts[:-1, None] + np.diff(cuts)[:, None] * (x + 1) / 2).ravel()
        qw = (np.diff(cuts)[:, None] * w / 2).ravel() * np.exp(-z * z / 2)
        nodes.extend(z)
        weights.extend(qw / qw.sum())
        point.extend(np.zeros(len(z)))
        if i == selected:
            nodes.append(car)
            weights.append(0.0)
            point.append(float(n))
    nodes = np.array(nodes)
    weights = np.array(weights)
    d = mean + width * nodes
    t = thermal.profiles()[active][0]
    filters = []
    phase = np.exp(2j * np.pi * (t[:, None] - origin) * d)
    late = phase[(t - t[0]) > 6].mean(axis=0)
    for mode in MODES:
        if mode == "line":
            filters.append(point)
            continue
        envelope = phase if mode.startswith("window") else phase[abs(t) <= 1.25]
        fourier = envelope.mean(axis=0)
        if mode.endswith("-late"):
            fourier = fourier - late
        k = thermal.kernel(d) * fourier
        filters.append(weights * (k / (weights @ k / n)).real)
    return d, weights, np.array(filters), np.array(offsets)


def local(d0, d1, spacing, clock, measured):
    """Two preparation models, 24 plain controls and ten refocused targets."""
    d0, d1 = np.broadcast_arrays(d0, d1)
    ds = (d0.ravel(), d1.ravel())
    initial = np.stack(
        [
            pulses.propagate(*ds, pulses.PREP[s], spacing, clock)[:, :, 0]
            for s in records.STATES
        ],
        axis=-1,
    )
    plain = pulses.propagate(*ds, pulses.PLAIN, spacing, clock)
    out = np.empty((2, 34, *d0.shape))
    basis = measured[:3].diagonal(axis1=1, axis2=2).real

    def pop(u, a):
        return abs(u[:, a, :]) ** 2 - abs(u[:, a + 1, :]) ** 2

    for j, (a, seq) in enumerate(controls.ANALYZERS.values()):
        u = pulses.propagate(*ds, seq, spacing, clock) @ plain if seq else plain
        for prep, z in enumerate((pop(u, a) @ basis.T, pop(u @ initial[:, :, :3], a))):
            out[prep, j:24:8] = z.T.reshape((3, *d0.shape))
    for j, (seq, a) in enumerate(((pulses.A, 1), (pulses.B, 0))):
        u = pulses.propagate(*ds, seq, spacing, clock)

        def project(i):
            v = u[:, i, :]
            return np.einsum("ni,sij,nj->ns", v, measured, v.conj(), optimize=True).real

        for prep, z in enumerate((project(a) - project(a + 1), pop(u @ initial, a))):
            out[prep, 24 + 5 * j : 29 + 5 * j] = z.T.reshape((5, *d0.shape))
    return out


def coefficients(n, order, clock, spacing):
    p = json.loads(line.CALIBRATION.read_text())
    axes = [
        grid(
            n,
            order,
            p["scan_offset_MHz"][a],
            p["free"]["width_MHz"][a],
            p["free"]["origin_us"][a],
            a,
        )
        for a in range(2)
    ]
    x, wx, fx, ix = axes[0]
    y, wy, fy, iy = axes[1]
    result = np.empty((len(MODES), 2, 34, n, n))
    measured = forecast.inputs()
    for i, start in enumerate(ix):
        cut = slice(start, ix[i + 1] if i + 1 < n else len(x))
        # Split wide tail bins to keep pulse propagation memory bounded.
        for left in range(start, cut.stop, 12):
            sl = slice(left, min(cut.stop, left + 12))
            z = local(x[sl, None], y[None, :], spacing, clock, measured)
            for a in (0, 1):
                ids = np.flatnonzero(np.array(ACTIVE) == a)
                vals = z[:, ids]
                for mode in range(len(MODES)):
                    aweight = fx[mode, sl] if a == 0 else wx[sl]
                    bweight = wy if a == 0 else fy[mode]
                    agg = np.add.reduceat(
                        np.einsum("pcxy,x->pcy", vals, aweight) * bweight, iy, axis=-1
                    )
                    if left == start:
                        result[mode][:, ids, i, :] = agg
                    else:
                        result[mode][:, ids, i, :] += agg
    return result


def build(job):
    n, order, (name, clock, spacing), out = job
    np.savez_compressed(
        out / (name + ".npz"), response=coefficients(n, order, clock, spacing)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--bins", type=int, default=32)
    p.add_argument("--order", type=int, default=8)
    p.add_argument("--workers", type=int, default=3)
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    jobs = [(args.bins, args.order, s, args.out) for s in SCHEDULES]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(build, jobs))
