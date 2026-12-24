"""Use every archived native output except the disputed A/12/1122 for calibration."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
from statistics import mean

import numpy as np
from .. import records, uncertainty
from ..broadening import controls, forecast, line, pulses
from ..broadening.study import PREPARATIONS, write
from ..pairing import bounds, probe, response

ROUTES = {"plain": pulses.PLAIN, "A": pulses.A, "B": pulses.B}
KEY = ("A", "12", "1122")
OTHER = ("B", "12", "0011")


def channels():
    data = records.calibrated()
    return [
        (route, s, k)
        for route in ROUTES
        for s in records.STATES
        if records.folder(s, route) in data
        for k in data[records.folder(s, route)]
    ]


def data_vectors(keys):
    data = records.calibrated()
    ys, errors = [], []
    for route, s, k in keys:
        native = data[records.folder(s, route)]
        ys.append(float(mean(native[k])))
        errors.append(float(uncertainty.echo_errors(native)[k]))
    return np.array(ys), np.array(errors)


def native(ds, clock, spacing, keys, measured):
    step = lambda seq: pulses.propagate(*ds, seq, spacing, clock)
    initial = np.stack([step(pulses.PREP[s])[:, :, 0] for s in records.STATES], axis=-1)
    result = np.empty((2, len(keys), len(ds[0])))
    tips = {k: step(tip) for k, (_, tip) in controls.ANALYZERS.items() if tip}
    for route, seq in ROUTES.items():
        base = step(seq)
        for k, (a, tip) in controls.ANALYZERS.items():
            selection = [
                (i, records.STATES.index(s))
                for i, (r, s, ch) in enumerate(keys)
                if r == route and ch == k
            ]
            if not selection:
                continue
            ids, states = map(list, zip(*selection))
            u = tips[k] @ base if tip else base
            ps = u @ initial
            result[1, ids] = (
                abs(ps[:, a, states]) ** 2 - abs(ps[:, a + 1, states]) ** 2
            ).T
            for sign, row in ((1, a), (-1, a + 1)):
                v = u[:, row]
                q = np.einsum(
                    "ni,sij,nj->sn", v, measured[states], v.conj(), optimize=True
                ).real
                if sign == 1:
                    result[0, ids] = q
                else:
                    result[0, ids] -= q
    return result


def axes(n, order):
    p = json.loads(line.CALIBRATION.read_text())
    return [
        response.grid(
            n,
            order,
            p["scan_offset_MHz"][a],
            p["free"]["width_MHz"][a],
            p["free"]["origin_us"][a],
            a,
        )
        for a in range(2)
    ]


def integrate(n, order, modes, active, calculate):
    """Integrate multiple linear signed readouts, retaining both bin indices."""
    (x, wx, fx, ix), (y, wy, fy, iy) = axes(n, order)
    out = None
    for i, (start, end) in enumerate(zip(ix, [*ix[1:], len(x)])):
        for left in range(start, end, 6):
            sl = slice(left, min(left + 6, end))
            ds = tuple(v.ravel() for v in np.broadcast_arrays(x[sl, None], y[None, :]))
            block = calculate(ds)
            block = block.reshape(*block.shape[:2], len(x[sl]), len(y))
            if out is None:
                out = np.zeros((len(modes), *block.shape[:2], n, n))
            for a in (0, 1):
                ids = np.flatnonzero(active == a)
                z = block[:, ids]
                for j, mode in enumerate(modes):
                    k = response.MODES.index(mode)
                    w0, w1 = (fx[k, sl], wy) if a == 0 else (wx[sl], fy[k])
                    weighted = np.einsum("pcxy,x->pcy", z, w0) * w1
                    out[j][:, ids, i] += np.add.reduceat(weighted, iy, axis=-1)
    return out


def grid_job(job):
    n, order, out, (name, clock, spacing), modes = job
    keys = channels()
    measured = forecast.inputs()
    active = np.array([controls.ANALYZERS[k][0] for _, _, k in keys])
    z = integrate(
        n, order, modes, active, lambda ds: native(ds, clock, spacing, keys, measured)
    )
    np.savez_compressed(out / (name + ".npz"), data=z, modes=modes, keys=keys)


def transport(n, z, keys, corr=None):
    original = [("plain", s, k) for s in records.STATES[:3] for k in controls.ANALYZERS]
    original += [
        (r, s, k) for r, k in (("A", "1122"), ("B", "0011")) for s in records.STATES
    ]
    return bounds.Pairings(n, z[[keys.index(key) for key in original]], corr)


def score(path, n, keys, measured, errors):
    i, j = keys.index(KEY), keys.index(OTHER)
    ids = np.delete(np.arange(len(keys)), i)
    obj = np.r_[np.zeros(n * n), 1.0]
    labels = ["/".join(k) for k in keys]
    summaries, details = [], []
    with np.load(path) as data:
        if data["keys"].tolist() != [list(k) for k in keys]:
            raise ValueError("Archive channels have changed order")
        for idx, mode in enumerate(data["modes"]):
            for prep, name in enumerate(PREPARATIONS):
                z = data["data"][idx, prep].reshape(len(keys), n * n)
                # Reuse the transport constraints and checked LP solver.
                lp = transport(n, z, keys)
                c, y, b = z[ids], measured[ids], errors[ids]
                mat = np.c_[np.r_[c, -c], -np.r_[b, b]]
                res = lp.solve(obj, mat, np.r_[y, -y], extra=True)
                info = dict(schedule=path.stem, mode=mode, prep=name)
                pred = z @ res.x[:-1]
                worst = ids[np.argmax(abs((pred[ids] - y) / b))]
                row = dict(
                    **info,
                    minimum_band=res.fun,
                    worst=labels[worst],
                    gap_min="",
                    gap_max=""
                )
                if res.fun <= 1:
                    m = np.r_[c, -c]
                    limits = np.r_[y + b, -y + b]
                    gap = z[i] - z[j]
                    row.update(
                        gap_min=lp.solve(gap, m, limits).fun,
                        gap_max=-lp.solve(-gap, m, limits).fun,
                    )
                summaries.append(row)
                for k, label in enumerate(labels):
                    details.append(
                        dict(
                            **info,
                            channel=label,
                            held_out=k == i,
                            observed=measured[k],
                            allowance=errors[k],
                            compromise_prediction=pred[k],
                            prediction_minus_observed=pred[k] - measured[k]
                        )
                    )
    return summaries, details


def witnesses(path, n, keys, measured, errors):
    pair_dir = Path(probe.__file__).parent
    i = keys.index(KEY)
    with np.load(path) as data:
        z = data["data"][data["modes"].tolist().index("window"), 1].reshape(
            len(keys), n * n
        )
    rows = []
    for file in ("paired_ensembles.json", "correlated_ensembles.json"):
        pair = json.loads((pair_dir / file).read_text())
        for sign, w in pair["witnesses"].items():
            pred = z @ probe.mass(w).ravel()
            for k, label in enumerate(keys):
                rows.append(
                    dict(
                        correlation=pair["settings"]["correlation"],
                        witness=sign,
                        channel="/".join(label),
                        held_out=k == i,
                        observed=measured[k],
                        allowance=errors[k],
                        prediction=pred[k],
                        prediction_minus_observed=pred[k] - measured[k],
                    )
                )
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--order", type=int, default=6)
    p.add_argument("--bins", type=int, default=64)
    p.add_argument("--schedule", nargs="+", default=[s[0] for s in response.SCHEDULES])
    p.add_argument("--modes", nargs="+", choices=response.MODES, default=response.MODES)
    p.add_argument("--workers", type=int, default=5)
    p.add_argument("--score", action="store_true")
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    schedules = [s for s in response.SCHEDULES if s[0] in args.schedule]
    if not args.score:
        with ProcessPoolExecutor(args.workers) as pool:
            list(
                pool.map(
                    grid_job,
                    [
                        (args.bins, args.order, args.out, s, args.modes)
                        for s in schedules
                    ],
                )
            )
    else:
        keys = channels()
        measured, errors = data_vectors(keys)
        with ProcessPoolExecutor(args.workers) as pool:
            jobs = [
                pool.submit(
                    score, args.out / (s[0] + ".npz"), args.bins, keys, measured, errors
                )
                for s in schedules
            ]
            scored = [j.result() for j in jobs]
        write(args.out / "archive_bounds.csv", [r for s, _ in scored for r in s])
        write(args.out / "archive_residuals.csv", [r for _, d in scored for r in d])
        if (
            args.bins == 64
            and "window" in args.modes
            and "center-0.54" in args.schedule
        ):
            write(
                args.out / "witness_residuals.csv",
                witnesses(
                    args.out / "center-0.54.npz", args.bins, keys, measured, errors
                ),
            )
