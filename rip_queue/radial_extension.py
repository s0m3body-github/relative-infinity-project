"""Diagnostic change of range, spacing and angular-momentum cutoff."""

from copy import copy
from itertools import product
import numpy as np
from . import radial_phase as rp

DOMAINS = (
    ("sheet", tuple(range(1, 17))),
    ("sheet", tuple(range(1, 21))),
    ("sheet", tuple(range(1, 25))),
    ("sheet", tuple(range(2, 25, 2))),
    ("sheet", tuple(np.linspace(1.0, 24.0, 16))),
    ("ball", tuple(range(1, 25))),
)
LAST = 80
FOLDS = ("all", "back", "pair", "54.4", "54", "50", "30", "16.5", "100")


def select(model, key, fold):
    selected = rp.train_keys([key], "all" if fold == "back" else fold)
    if not selected:
        return np.zeros_like(model.mask)
    if fold == "back" and key.endswith("-54.4"):
        return model.mask & (model.row_angles != 140)
    return model.mask.copy()


def prepare(path, key, index, last=LAST):
    law, radii = DOMAINS[index]
    m = copy(rp.basis(path, key, last))
    m.phase = rp.profile(m, rp.source(path)[key]["energy"], law, "spin", radii)
    m.size = m.phase.shape[1]
    return m


def fit(job):
    path, index, fold, seed, steps = job
    beams = []
    for key in rp.train_keys(rp.source(path), "all" if fold == "back" else fold):
        b = prepare(path, key, index)
        b.mask = select(b, key, fold)
        beams.append(b)
    x, n, status = rp.solve(beams, seed, steps)
    errors = rp.objective(beams, x)[0]
    return dict(
        law=DOMAINS[index][0],
        family="spin",
        index=index,
        fold=fold,
        seed=seed,
        extended=True,
        nfev=n,
        status=status,
        coefficients=x.tolist(),
        training=rp.summary(errors),
    )


def jobs(path, shard, repeats, steps):
    for fold, index, seed in product(
        FOLDS, range(len(DOMAINS)), range(shard, repeats, 2)
    ):
        yield path, index, fold, seed, steps


if __name__ == "__main__":
    rp.launch(__doc__, jobs, fit)
