"""Can the successful 54.4 eV columns be retuned by complex gains at other energies?"""

from fractions import Fraction
from functools import lru_cache
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from . import excitation_donors as donors, excitation_inverse as inv, radial_phase as rp
from .return_bounds import angular_columns
from .data import save, sha
from .approach_replay import RELATIVE, RADIAL

GROUPS = {
    "common": (0, 0, 0, 0),
    "spin": (0, 1, 0, 1),
    "shell": (0, 0, 1, 1),
    "both": (0, 1, 2, 3),
}


def vector(z):
    return np.r_[1.0, np.stack([z.real, z.imag, abs(z) ** 2], axis=1).ravel()]


def interpolate(read, n):
    """No interference between spin sectors or between 2s and 2p in these readings."""
    zero = np.zeros(n, complex)
    c = read(zero)
    cols = [c]
    for unit in np.eye(n, dtype=complex):
        p, m = read(unit), read(-unit)
        a = (p + m) * 0.5 - c
        cols.extend([(p - m) * 0.5, read(1j * unit) - c - a, a])
    return np.stack(cols, axis=1)


def group(q, indices):
    out = np.zeros((len(q), 1 + 3 * (1 + max(indices))))
    out[:, 0] = q[:, 0]
    for i, k in enumerate(indices):
        out[:, 1 + 3 * k : 4 + 3 * k] += q[:, 1 + 3 * i : 4 + 3 * i]
    return out


def verify(q, weights):
    """Exact minimum of a positive combination of the archived binary quadratics."""
    if not weights or min(weights.values()) < 0:
        raise ValueError("Nonnegative weights required")
    total = [
        sum(
            Fraction(float(w)) * Fraction(float(q[int(i), k]))
            for i, w in weights.items()
        )
        for k in range(q.shape[1])
    ]
    bound = total[0]
    for i in range(1, len(total), 3):
        x, y, a = total[i : i + 3]
        if a == x == y == 0:
            continue
        if a <= 0:
            return -np.inf
        bound -= (x * x + y * y) / (4 * a)
    return float(bound)


def separate(q):
    """Linear programming proposes witnesses. Only strictly positive checked minima count."""
    scale = np.max(abs(q), axis=1)
    scale[scale == 0] = 1.0
    z = q / scale[:, None]
    # Lift each x² + y² to an independent t and successively require t >= x² + y²
    # by supporting planes. The dual weights are proposals only. No radius cutoff.
    m = (z.shape[1] - 1) // 3
    matrix = np.column_stack([z[:, 1:], -np.ones(len(z))])
    rhs = -z[:, 0]
    bounds = [(None, None), (None, None), (0, None)] * m + [(None, None)]
    for _ in range(15):
        res = linprog(
            np.eye(z.shape[1])[-1], A_ub=matrix, b_ub=rhs, bounds=bounds, method="highs"
        )
        if not res.success:
            break
        if res.fun > 1e-9:
            weights = -res.ineqlin.marginals[: len(q)]
            candidate = {
                int(i): float(weights[i] / scale[i])
                for i in np.flatnonzero(weights > 0)
            }
            if candidate and verify(q, candidate) > 1e-9:
                return candidate
        added = False
        for i, (x, y, t) in enumerate(res.x[:-1].reshape(-1, 3)):
            if x * x + y * y > t + 1e-9:
                cut = np.zeros(matrix.shape[1])
                cut[3 * i : 3 * i + 3] = [2 * x, 2 * y, -1]
                matrix = np.vstack([matrix, cut])
                rhs = np.r_[rhs, x * x + y * y]
                added = True
        if not added:
            break
    # A degenerate linear program may assign zero curvature to a group.
    # Require positive curvature and cancel first derivatives at the origin.
    curv = z[:, 3::3].T
    eq = np.vstack((np.ones(len(z)), z[:, 1::3].T, z[:, 2::3].T))
    res = linprog(
        -z[:, 0],
        A_ub=-curv,
        b_ub=np.full(len(curv), -1e-7),
        A_eq=eq,
        b_eq=np.eye(len(eq))[0],
        bounds=(0, None),
        method="highs",
    )
    if res.success and -res.fun > 1e-9:
        candidate = {
            int(i): float(res.x[i] / scale[i]) for i in np.flatnonzero(res.x > 0)
        }
        if verify(q, candidate) > 1e-9:
            return candidate
    return None


@lru_cache(maxsize=12)
def prepare(n, e):
    key = f"{n}-{e:g}"
    d = rp.basis(donors.INPUT, key, 24)
    cols, names = angular_columns(e, d.angles, d.speed, range(25))
    j, a, _, s = np.array(names).T
    raw = {
        (int(k), a, l, h): complex(*v)
        for k, row in rp.source(donors.INPUT)[key]["run"]["partials"][
            str(float(e))
        ].items()
        for a, l, u, v, _ in row["columns"]
        for h, v in enumerate((u, v))
    }
    initial = np.array([raw[k] for k in names])
    room = np.array(
        [1 - abs(1 + raw[k, 0, k, h]) ** 2 for k in range(25) for h in (0, 1)]
    )
    return d, cols, 2 * j + s, 2 * (a - 1) + s, initial, room


def quadratics(n, e, dz):
    d, cols, blocks, groups, initial, room = prepare(n, e)
    # Multiply ratio inequalities by their nonnegative denominators.
    ratio = np.array(
        [r["channel"] in ("lam", "real", "imag", "s_over_p") for r in d.rows]
    )
    ids = np.flatnonzero(d.mask)
    pidx = np.array(d.ix[0])
    low, high = d.obs - d.below, d.obs + d.above
    labels = [
        f"{n}/{d.rows[i]['channel']}/{d.rows[i]['angle']}/{side}"
        for side in ("lo", "hi")
        for i in ids
    ]
    labels.extend(f"{n}/supply/{i//2}/{i%2}" for i in range(len(room)))

    def read(gains):
        z = dz * gains[groups]
        amp = d.base + cols @ z
        y = d.detector(amp, np.zeros((*amp.shape, 1), complex))[0]
        intensity = (abs(amp) ** 2 @ np.array([0.25, 0.75])) * d.speed
        den = np.where(ratio, (intensity[:, 2] + 2 * intensity[:, 3])[pidx], 1)
        excess = np.bincount(blocks, abs(initial + z) ** 2) - room
        return np.r_[((low - y) * den)[ids], ((y - high) * den)[ids], excess]

    q = interpolate(read, 4)
    for probe in (np.ones(4, complex), np.array([0.3 + 0.4j, -0.7j, -0.2, 0.9 - 0.1j])):
        np.testing.assert_allclose(
            q @ vector(probe), read(probe), atol=5e-13, rtol=1e-12
        )
    return q, labels


def loosen(q, reserve=1.0e-11):
    """Allow 1e-12 in each grouped coefficient. An identically absent group stays absent."""
    if reserve < 1.0e-12:
        raise ValueError("Coefficient allowance too small")
    m = q.shape[1] // 3
    live = np.any(q[:, 1:].reshape(len(q), m, 3) != 0, axis=2)
    b = q.copy()
    # |x|+|y| <= 1 + x²+y². Leave slack in the rounded subtraction.
    b[:, 0] = np.nextafter(q[:, 0] - (1 + m) * reserve, -np.inf)
    b[:, 3::3] = np.where(live, np.nextafter(q[:, 3::3] - 2 * reserve, -np.inf), 0.0)
    return b


def certificates(q, labels):
    out = {}
    for name, groups in GROUPS.items():
        cuts = loosen(group(q, groups))
        weights = separate(cuts)
        if weights:
            out[name] = dict(
                margin=verify(cuts, weights),
                weights={labels[i]: v for i, v in weights.items()},
            )
    return out


def inputs():
    selection = json.loads(RELATIVE.read_bytes())["selection"]
    files = [donors.ROOT / f"donors-{shard}.jsonl" for shard in (0, 1)]
    lines = [p.read_bytes().splitlines() for p in files]
    weights = inv.beam(donors.INPUT, "34", 24).sqrtw
    records = []
    for shard, i in selection["order"]:
        trial = json.loads(lines[shard][i])
        if trial["inputs"] != sha_input():
            raise ValueError("Changed source table")
        u, v = np.split(np.array(trial["x"]), 2)
        dz = np.zeros(len(weights), complex)
        dz[: len(u)] = (u + 1j * v) / weights[: len(u)]
        records.append(dz)
    return records, selection, files


@lru_cache
def sha_input():
    return sha(donors.INPUT)


def replay():
    records, selection, files = inputs()
    report = dict(
        inputs={p.name: sha(p) for p in [RELATIVE, RADIAL, donors.INPUT, *files]},
        order=selection["order"],
        fletcher=selection["fletcher"]["passing"],
        beams={},
    )
    for e in (54.0, 30.0, 16.5, 50.0, 100.0):
        result = report["beams"][f"{e:g}"] = []
        for i, dz in enumerate(records):
            panels = [quadratics(n, e, dz) for n in (34, 36)]
            q = np.vstack([p[0] for p in panels])
            labels = panels[0][1] + panels[1][1]

            def count(gain):
                y = q @ vector(np.full(4, gain, complex))
                return max(y)

            entry = dict(bare=float(count(0)), fixed=float(count(1)))
            if entry["bare"] > 0:
                entry["excluded"] = certificates(q, labels)
                mask = np.array(["/supply/" not in k for k in labels])
                entry["detector_only"] = certificates(q[mask], np.array(labels)[mask])
            result.append(entry)
        for k in ("excluded", "detector_only"):
            print(
                e,
                k,
                {name: sum(name in r.get(k, {}) for r in result) for name in GROUPS},
                flush=True,
            )
    return report


if __name__ == "__main__":
    import sys

    save(Path(sys.argv[1]), replay())
