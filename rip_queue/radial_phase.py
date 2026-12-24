"""One real radial interaction shared by all collision energies and target bases."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from copy import copy
from functools import lru_cache
import json
from pathlib import Path
from itertools import product

import numpy as np
from scipy.special import spherical_jn
from scipy.optimize import least_squares

from quantum.electron_current.collision_light.readout import HARTREE_EV
from .exit_phase import projection
from .phase_transfer import source, basis
from .data import sha

LAST = 56
FOLDS = ("pair", "54.4", "all", "16.5", "30", "50", "54", "100")
RADII = ((1.0, 2.0, 4.0, 8.0), tuple(range(2, 17, 2)), tuple(range(1, 17)))
LAWS = ("ray", "ball", "sheet")
FAMILIES = ("orbital", "split", "spin")


def kernel(law, ell, k, r):
    """Phase per coefficient in atomic units, positive for extra attraction."""
    if np.any(np.asarray(k) <= 0) or np.any(np.asarray(r) <= 0):
        raise ValueError("An open exit and a positive radius are required")
    x = k * r
    if law == "ray":
        return np.sqrt(np.maximum(0.0, 1 - ((ell + 0.5) / x) ** 2)) / k
    j = spherical_jn(ell, x)
    if law == "sheet":
        return 2 * k * r * r * j * j
    if law == "ball":
        jm = np.where(ell == 0, np.cos(x) / x, spherical_jn(np.maximum(0, ell - 1), x))
        return k * r * r * (j * j - jm * spherical_jn(ell + 1, x))
    raise ValueError(law)


def train_keys(keys, fold):
    if fold not in FOLDS:
        raise ValueError(fold)
    omit = {"54", "54.4"} if fold == "pair" else {fold}
    return [
        s
        for s in keys
        if s.split("-")[0] in ("34", "36") and s.split("-")[1] not in omit
    ]


def profile(model, energy, law, family, radii):
    units = projection(model.names, family, shared=True)
    _, a, ell, _ = np.array(model.names).T
    k = np.sqrt(2 * energy / HARTREE_EV) * model.speed[0, a]
    fields = kernel(law, ell[:, None], k[:, None], np.array(radii)[None, :])
    return (fields[:, :, None] * units[:, None, :]).reshape(len(k), -1)


def prepare(path, key, law, family, index, last=LAST):
    model = copy(basis(path, key, last))
    energy = source(path)[key]["energy"]
    model.phase = profile(model, energy, law, family, RADII[index])
    model.size = model.phase.shape[1]
    return model


def summary(err):
    if not np.all(np.isfinite(err)):
        raise ArithmeticError("Nonfinite signed error")
    return dict(
        passes=int(sum(abs(err) <= 1)),
        total=len(err),
        worst=float(max(abs(err))),
        rms=float(np.mean(err**2) ** 0.5),
    )


def objective(beams, x):
    residuals, derivatives = [], []
    for model in beams:
        err, jac = model.residual(x)
        use = model.mask
        residuals.append(err[use])
        derivatives.append(jac[use])
    return np.concatenate(residuals), np.vstack(derivatives)


def solve(beams, seed, steps):
    size = beams[0].size
    start = (
        np.zeros(size)
        if seed == 0
        else np.random.default_rng(12613000 + seed).normal(
            0.0, (0.02, 0.07, 0.17)[seed % 3], size
        )
    )

    @lru_cache(maxsize=1)
    def evaluate(key):
        x = np.array(key)
        err, jac = objective(beams, x)
        # Multiple solutions can reach the same acceptance bands. Penalize
        # coefficient norm weakly, then rank independently of held scores.
        excess = np.maximum(0.0, abs(err) - 0.98)
        return (
            np.r_[np.sign(err) * excess, 0.002 * x],
            np.vstack((jac * (excess > 0)[:, None], 0.002 * np.eye(size))),
        )

    result = least_squares(
        lambda x: evaluate(tuple(x))[0],
        start,
        jac=lambda x: evaluate(tuple(x))[1],
        max_nfev=steps,
        method="lm",
    )
    return result.x, result.nfev, result.status


def fit(job):
    path, law, family, index, fold, seed, steps = job
    beams = [
        prepare(path, key, law, family, index) for key in train_keys(source(path), fold)
    ]
    x, n, status = solve(beams, seed, steps)
    errors = objective(beams, x)[0]
    return dict(
        law=law,
        family=family,
        index=index,
        seed=seed,
        fold=fold,
        nfev=n,
        status=status,
        coefficients=x.tolist(),
        training=summary(errors),
    )


def jobs(path, shard, repeats, steps):
    for fold, index, law, family, seed in product(
        FOLDS, range(len(RADII)), LAWS, FAMILIES, range(shard, repeats, 2)
    ):
        yield path, law, family, index, fold, seed, steps


def launch(description, generate, worker):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("shard", type=int, choices=(0, 1))
    parser.add_argument("--workers", type=int, default=20)
    parser.add_argument("--repeats", type=int, default=8)
    parser.add_argument("--steps", type=int, default=120)
    args = parser.parse_args()
    digest = sha(args.inputs)
    todo = generate(args.inputs, args.shard, args.repeats, args.steps)
    with args.output.open("x") as stream, ProcessPoolExecutor(args.workers) as pool:
        for record in pool.map(worker, todo):
            print(
                json.dumps(
                    dict(**record, inputs=digest, steps=args.steps), allow_nan=False
                ),
                file=stream,
                flush=True,
            )


if __name__ == "__main__":
    launch(__doc__, jobs, fit)
