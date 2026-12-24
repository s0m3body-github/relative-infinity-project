"""Fit free exit amplitudes to diagnose which total angular momenta must change."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from .backward_comparison import intervals
from .backward_ladder import score
from .interior_detector import observables
from .phase_memory import HELD, reference_mask
from .return_bounds import angular_design
from .satellite_hydrogen import packet
from .shape_amplitudes import FreeSources


def fit(record, sectors, seed):
    det, modes, names = angular_design(record, sectors)
    rows = record["rows"]
    priority = reference_mask(rows)
    use = [r for r, keep in zip(rows, priority, strict=True) if keep]
    model = FreeSources(
        det.base,
        det.speed,
        modes,
        [det.angles.index(r["angle"]) for r in use],
        [r["channel"] for r in use],
    )
    lo, hi = intervals(use)
    obs = np.array([r["data"]["observed"] for r in use])
    rng = np.random.default_rng(seed)
    n = len(names)
    start = (
        np.zeros(2 * n)
        if seed == 0
        else rng.normal(0, (0.01, 0.05, 0.2)[seed % 3], 2 * n)
    )

    @lru_cache(maxsize=1)
    def evaluate(key):
        y, jac = model.evaluate(np.array(key))
        widths = np.where(y >= obs, hi - obs, obs - lo)
        err = (y - obs) / widths
        return (
            np.sign(err) * np.maximum(abs(err) - 0.98, 0),
            jac * ((abs(err) > 0.98) / widths)[:, None],
        )

    opt = least_squares(
        lambda x: evaluate(tuple(x))[0],
        start,
        jac=lambda x: evaluate(tuple(x))[1],
        max_nfev=400,
        tr_solver="exact",
    )
    table = [
        observables(a[None], speed)
        for a, speed in zip(model.amplitudes(opt.x), det.speed, strict=True)
    ]
    y = np.array([table[det.angles.index(r["angle"])][r["channel"]][0] for r in rows])
    np.testing.assert_allclose(
        y[priority], model.evaluate(opt.x)[0], rtol=1e-9, atol=1e-12
    )
    result = score(y, rows, np.flatnonzero(priority))
    return dict(
        model=record["model"],
        sectors=sectors,
        seed=seed,
        nfev=opt.nfev,
        norm=float(np.linalg.norm(opt.x)),
        modes=names,
        real_imag=opt.x.tolist(),
        **result
    )


def job(args):
    root, model, sectors, seed = args
    return fit(packet(model, HELD, root), sectors, seed)


def trials(root, shard, repeats):
    # Full bands and one additional partial wave on top of J=0,1,2.
    sectors = [tuple(range(j + 1)) for j in range(2, 7)]
    sectors.extend((0, 1, 2, j) for j in range(4, 13))
    for seed in range(shard, repeats, 2):
        for waves in sectors:
            for model in ("34", "36", "radial", "angular", "12"):
                yield root, model, waves, seed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("shard", type=int, choices=(0, 1))
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--repeats", type=int, default=32)
    args = parser.parse_args()
    with args.output.open("x") as stream, ProcessPoolExecutor(args.workers) as pool:
        for item in pool.map(job, trials(args.inputs, args.shard, args.repeats)):
            print(json.dumps(item, allow_nan=False), file=stream, flush=True)


if __name__ == "__main__":
    main()
