"""Exploratory radius truncations and grouped angle validation of the mixed sheet."""

from . import radial_mixing as mix
from . import radial_phase as rp
import numpy as np
from itertools import product

ANGLES = (4, 6, 8, 10, 15, 20, 25, 30, 40, 60, 70, 80, 90, 100, 120, 140)
BASE = ("all", "expanded", "angle-140", "angle-10", "ends", "pair", "54.4")
FOLDS = (*BASE, *(f"angle-{a}" for a in ANGLES if a not in (10, 140)))
COUNTS = (6, 8, 10, 12, 14, 16)


def include(key, fold):
    if fold not in FOLDS:
        raise ValueError(fold)
    if fold == "expanded":
        return key.split("-")[0] in ("34", "36", "g2")
    return bool(rp.train_keys([key], fold if fold in ("pair", "54.4") else "all"))


def select(model, key, fold):
    if not include(key, fold):
        return np.zeros_like(model.mask)
    if key.endswith("-54.4"):
        if fold.startswith("angle-"):
            return model.mask & (model.row_angles != int(fold.split("-")[1]))
        if fold == "ends":
            return model.mask & ~np.isin(model.row_angles, (10, 140))
    return model.mask.copy()


def prepare(path, key, count, last=rp.LAST):
    b = mix.prepare(path, key, "sheet", "spin", 2, 2, last)
    b.phase = b.phase[:, : 6 * count].copy()
    b.size = b.phase.shape[1]
    return b


def fit(job):
    path, count, fold, seed, steps = job
    beams = []
    for key in rp.source(path):
        if include(key, fold):
            b = prepare(path, key, count)
            b.mask = select(b, key, fold)
            beams.append(b)
    x, n, status = rp.solve(beams, seed, steps)
    errors = rp.objective(beams, x)[0]
    return dict(
        law="sheet",
        family="spin",
        index=2,
        mode=2,
        count=count,
        fold=fold,
        seed=seed,
        nfev=n,
        status=status,
        coefficients=x.tolist(),
        training=rp.summary(errors),
    )


def jobs(path, shard, repeats, steps):
    for fold in FOLDS:
        for count, seed in product(
            COUNTS if fold in BASE else (16,), range(shard, repeats, 2)
        ):
            yield path, count, fold, seed, steps


if __name__ == "__main__":
    rp.launch("Radial truncations and angle holdouts", jobs, fit)
