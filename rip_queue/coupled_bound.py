"""Simultaneous orbital bounds for the three proposed reciprocal mixing frames."""

import json
from math import ceil
import numpy as np
from quantum.electron_current.collision_light.readout import SPIN_WEIGHTS, HARTREE_EV

from .radial_inputs import ROOT
from . import radial_mixing as mix
from .phase_transfer import source
from .data import save, sha
from .interior_intervals import decode
from .screened_bound import laplace
from .return_bounds import angular_columns


def proposal(y, b, r):
    """Only choose multipliers here. Feasibility is checked separately."""
    a = y - b.sum(axis=1)
    x = y
    for _ in range(60):
        g = b.conj().T @ x
        x = a + b @ np.exp(1j * np.clip(np.angle(g), -r, r))
    g = b.conj().T @ x
    multipliers = np.maximum(0, abs(g.imag) / np.tan(r) - g.real)
    trial = []
    for f in np.geomspace(0.0001, 10, 60):
        d = abs(g + multipliers) + 1e-14 + f * np.linalg.norm(b, axis=0) / np.sin(r)
        l = np.maximum(0, d * np.cos(r) - g.real)
        m = np.eye(3) - (b / d) @ b.conj().T
        if np.linalg.eigvalsh(m)[0] <= 1e-5:
            continue
        v = b.conj().T @ a + l
        h = b @ (v / d)
        upper = (
            np.vdot(a, a).real
            + np.sum(d - 2 * l * np.cos(r) + abs(v) ** 2 / d)
            + np.vdot(h, np.linalg.solve(m, h)).real
        )
        trial.append((upper, d, l))
    return min(trial, key=lambda x: x[0])[1:]


def verify_spin(y, b, r, d, l):
    """Schur complement of a diagonal quadratic majorant, in interval arithmetic."""
    from flint import acb, acb_mat, arb, ctx

    if not (len(y) == 3 and b.shape == (3, len(r)) and len(l) == len(d) == len(r)):
        raise ValueError("Incomplete spin sector")
    if not (np.all(d > 0) and np.all(l >= 0) and np.all((r > 0) & (r < np.pi))):
        raise ValueError("Invalid multipliers or phase interval")
    with ctx.workprec(192):

        def measured(z):
            return acb(arb(float(z.real), "1e-12"), arb(float(z.imag), "1e-12"))

        cols = [[measured(z) for z in col] for col in b.T]
        a = [measured(v) - sum(row) for v, row in zip(y, zip(*cols), strict=True)]
        m = [[acb(int(i == j)) for j in range(3)] for i in range(3)]
        h = [acb(0) for i in range(3)]
        total = sum(abs(v) ** 2 for v in a)
        for col, angle, diag, lam in zip(cols, r, d, l, strict=True):
            delta = arb(float(diag))
            mu = arb(float(lam))
            t = mu + sum(c.conjugate() * v for c, v in zip(col, a, strict=True))
            total += delta - 2 * mu * arb(float(angle)).cos() + abs(t) ** 2 / delta
            for i, u in enumerate(col):
                h[i] += u * t / delta
                for j, v in enumerate(col):
                    m[i][j] -= u * v.conjugate() / delta
        for n in range(1, 4):
            determinant = acb_mat([row[:n] for row in m[:n]]).det()
            if not (determinant.real > 0 and determinant.imag.contains(0)):
                raise ArithmeticError("Nonpositive Schur complement")
        z = acb_mat([[v] for v in h])
        total += (z.conjugate().transpose() * acb_mat(m).inv() * z)[0, 0].real
        upper = ceil(float(total.upper()) * 10**7 + 1) / 10**7
        if not total < arb(upper):
            raise ArithmeticError("Inconclusive interval")
        return upper


def blocks(record, exits, mode):
    from flint import ctx, arb

    speed = np.array(record["speed"])
    base = decode(record["amplitude"])
    cols, names = angular_columns(54.4, [10], speed[None, :], range(113))
    if [list(v) for v in names] != record["names"]:
        raise ValueError("Different incident sectors")
    original = decode(exits)
    np.testing.assert_allclose(
        cols[0] * original, decode(record["columns"]), rtol=0, atol=1e-14
    )
    index = {k: i for i, k in enumerate(names)}
    with ctx.workprec(384):
        inc = (2 * arb(54.4) / arb(HARTREE_EV)).sqrt()
        caps = {a: laplace(a, inc * arb(speed[a])) for a in (1, 2)}
        radii = np.empty(len(names))
        for j in range(113):
            w = mix.frame(j, mix.ANGLES[mode])
            for spin in (0, 1):
                keys = mix.keys(j, spin)
                ids = [index[key] for key in keys]
                cols[..., ids] = (cols[..., ids] @ w) * (w.T @ original[ids])
                for i, row in zip(ids, w.T, strict=True):
                    value = sum(
                        arb(v) ** 2 * caps[a][ell]
                        for v, (_, a, ell, _) in zip(row, keys, strict=True)
                    )
                    radii[i] = float(value.upper()) + 1e-7
                    if not value < arb(radii[i]):
                        raise ArithmeticError("Unresolved phase cap")
    for spin, share in enumerate(SPIN_WEIGHTS):
        scale = np.sqrt([share * speed[1], share * speed[2], 2 * share * speed[3]])
        ids = [i for i, k in enumerate(names) if k[3] == spin]
        yield scale * base[1:, spin], scale[:, None] * cols[0, 1:, spin][:, ids], radii[
            ids
        ]


def upper(record, exits, mode):
    # The amplitudes have been weighted by spin, speeds and magnetic multiplicity.
    bounds = []
    for y, b, r in blocks(record, exits, mode):
        d, l = proposal(y, b, r)
        bounds.append(verify_spin(y, b, r, d, l))
    return ceil(sum(bounds) * 1e6 + 1) / 1e6


def summarize(root):
    path = root / "inputs.json"
    data = json.loads((root / "screened.json").read_bytes())
    if data["inputs"] != sha(path):
        raise ValueError("Changed incident packet")
    output = {}
    for target, r in data["targets"].items():
        run = source(path)[target + "-54.4"]["run"]
        coefficients = {
            (int(j), a, l, s): col[2 + s]
            for j, p in run["partials"]["54.4"].items()
            for col in p["columns"]
            for a, l in [col[:2]]
            for s in (0, 1)
        }
        exits = [coefficients[tuple(k)] for k in r["names"]]
        limits = [upper(r, exits, mode) for mode in range(3)]
        print(target, limits, flush=True)
        output[target] = dict(exits=exits, upper=limits)
    save(
        root / "coupled.json",
        dict(screened_sha256=sha(root / "screened.json"), targets=output),
    )


if __name__ == "__main__":
    summarize(ROOT)
