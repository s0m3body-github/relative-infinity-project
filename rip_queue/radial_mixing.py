"""Reciprocal mixing between 2s and one real linear combination of 2p exits."""

from copy import copy
from functools import lru_cache
from itertools import product

import numpy as np
from quantum.electron_current.collision_light.readout import HARTREE_EV

from . import radial_phase as rp
from .exit_phase import projection
from .return_bounds import angular_columns

ANGLES = (np.pi / 4, np.pi / 8, -np.pi / 8)
FAMILIES = ("branch", "spin")


def frame(j, beta):
    """Columns are orthogonal modes in the (s, p+, p-) exit order."""
    c, s = np.cos(beta), np.sin(beta)
    if j == 0:
        return np.array([[c, -s], [-s, -c]])
    a, b = np.sqrt((j + 1) / (2 * j + 1)), np.sqrt(j / (2 * j + 1))
    return np.array([[c, -s, 0], [-a * s, -a * c, b], [b * s, b * c, a]])


def keys(j, spin):
    return [(j, 1, j, spin), (j, 2, j + 1, spin)] + ([(j, 2, j - 1, spin)] if j else [])


def apply(run, energy, names, phases, beta):
    """Apply one complete exit block per (J, spin) with an independent flux check."""
    label = str(float(energy))
    partials = dict(run["partials"][label])
    phase = dict(zip(names, phases, strict=True))
    if len(phase) != len(names) or not np.isfinite(phases).all():
        raise ValueError("Invalid phases")
    defect = 0.0
    for j in sorted({k[0] for k in names}):
        old = partials[str(j)]
        cols = [list(c) for c in old["columns"]]
        values = {tuple(c[:2]): c for c in cols}
        w = frame(j, beta)
        for spin in (0, 1):
            ids = keys(j, spin)
            z = np.array([complex(*values[a, l][2 + spin]) for _, a, l, _ in ids])
            factors = np.exp(1j * np.array([phase.pop(k) for k in ids]))
            out = w @ (factors * (w.T @ z))
            defect = max(defect, float(abs(np.vdot(out, out) - np.vdot(z, z))))
            for (_, a, l, _), v in zip(ids, out, strict=True):
                values[a, l][2 + spin] = [float(v.real), float(v.imag)]
        partials[str(j)] = dict(old, columns=cols)
    if phase or defect > 1e-12:
        raise ArithmeticError("Invalid coupled block")
    return dict(run, partials={**run["partials"], label: partials}), defect


def transform(model, run, energy, beta):
    """Precompute each moving eigenchannel's contribution at every detector."""
    m = copy(model)
    sectors = sorted({n[0] for n in m.names})
    cols, names = angular_columns(energy, m.angles, m.speed, sectors)
    assert names == m.names
    positions = {n: i for i, n in enumerate(names)}
    fields = np.zeros((len(names), len(names)))
    for j in sectors:
        w = frame(j, beta)
        amp = {
            (a, l): (x, y)
            for a, l, x, y, _ in run["partials"][str(float(energy))][str(j)]["columns"]
        }
        for spin in (0, 1):
            ns = keys(j, spin)
            ids = [positions[n] for n in ns]
            z = np.array([complex(*amp[a, l][spin]) for _, a, l, _ in ns])
            cols[..., ids] = (cols[..., ids] @ w) * (w.T @ z)
            fields[np.ix_(ids, ids)] = w.T**2
    m.basis = cols.reshape(-1, len(names))
    m.fields = fields
    if np.max(abs(m.basis.sum(axis=1) - model.basis.sum(axis=1))) > 1e-11:
        raise ArithmeticError("Projection failed to recover the raw outgoing wave")
    return m


def set_fields(m, energy, law, family, index):
    # The radial weight of an eigenchannel is the squared projection on
    # each projectile barrier. Distinct groups can have different strengths.
    _, a, ell, _ = np.array(m.names).T
    k = np.sqrt(2 * energy / HARTREE_EV) * m.speed[0, a]
    fields = m.fields @ rp.kernel(
        law, ell[:, None], k[:, None], np.array(rp.RADII[index])[None, :]
    )
    units = projection(m.names, family, shared=True)
    m.phase = (fields[:, :, None] * units[:, None, :]).reshape(len(k), -1)
    m.size = m.phase.shape[1]


@lru_cache(maxsize=24)
def rotated(path, key, mode, last):
    d = rp.source(path)[key]
    return transform(rp.basis(path, key, last), d["run"], d["energy"], ANGLES[mode])


def prepare(path, key, law, family, index, mode, last=rp.LAST):
    m = copy(rotated(path, key, mode, last))
    set_fields(m, rp.source(path)[key]["energy"], law, family, index)
    return m


def fit(job):
    path, law, family, index, mode, fold, seed, steps = job
    beams = [
        prepare(path, key, law, family, index, mode)
        for key in rp.train_keys(rp.source(path), fold)
    ]
    x, n, status = rp.solve(beams, seed, steps)
    errors = rp.objective(beams, x)[0]
    return dict(
        law=law,
        family=family,
        index=index,
        mode=mode,
        seed=seed,
        fold=fold,
        nfev=n,
        status=status,
        coefficients=x.tolist(),
        training=rp.summary(errors),
    )


def jobs(path, shard, repeats, steps):
    for mode, fold, index, law, family, seed in product(
        range(len(ANGLES)),
        rp.FOLDS,
        range(len(rp.RADII)),
        rp.LAWS,
        FAMILIES,
        range(shard, repeats, 2),
    ):
        yield path, law, family, index, mode, fold, seed, steps


if __name__ == "__main__":
    rp.launch(__doc__, jobs, fit)
