"""Project the same orbit and beam on each of the 23,627 arrival timestamps."""

from functools import lru_cache
from pathlib import Path
import numpy as np
from . import beam, epochs, archive
from .verify import BUILD

HERE = Path(__file__).parent
OUTPUT = HERE / "operators.npz"
COLS = (
    "PMRA",
    "PMDEC",
    "A1",
    "ECC",
    "PB",
    "T0",
    "OM",
    "OMDOT",
    "GAMMA",
    "DTH",
    "STIGMA",
    "H3",
    "PBDOT",
)
UNIT = np.array(
    [1.0, 1.0, 1e-6, 1e-6, 1e-12, 1e-9, 1e-6, 1e-6, 1e-6, 1e-6, 1.0, 1e-6, 1e-15]
)
N = epochs.N
DAYS = epochs.DAYS
# One row per standard deviation of each later timing control.
TRANSFORM = np.diag([0.04, 0.6, 0.9, 2.0, 2.0, 15.0, 40.0, 8.0])
TRANSFORM[4, 5] = -N * 0.002
TRANSFORM[7, 6] = -8.0 * DAYS / 365.25


def origin(rate):
    # Work in TCB differentials relative to the archived six-year parameter file.
    z = -N * rate * 1e-15
    span = N * epochs.P * (1 + z / 2 + z**2 / 6)
    return np.stack(
        np.broadcast_arrays(
            -4.46 + 4.4835123554321566,
            -2.8 + 0.5388327744192675,
            -1.2502108798,
            -0.37390281,
            -7954.93916889 + epochs.P * np.expm1(z) * 1e12,
            (DAYS - span) * 1e9 - 0.173193,
            (42.70880715352966 - 10.364986 * span / 365.25) * 1e6,
            16.657902634982,
        ),
        axis=-1,
    )


def displacement(values, base):
    return (values - base) @ np.linalg.inv(TRANSFORM)


def inputs(q, external, co=None):
    if co is None:
        co = beam.coefficients(q)
    rate = q["decay"] + external
    pk = np.stack(
        [
            q["gamma"] - 3587.209208010151,
            q["observed"],
            q["zeta"] - 0.9051824950325559,
            q["h3"] - 5.104201079104066,
            rate + 5293.803200736545,
        ],
        axis=1,
    )
    return np.column_stack(
        (origin(rate), pk, co.reshape(len(rate), -1), np.ones(len(rate)))
    )


def arrays(a):
    names = list(a["names"])
    d = a["d"]
    obs = d[:, [names.index(k) for k in COLS]] * UNIT
    nuisance = d[:, [i for i, k in enumerate(names) if k not in COLS]]
    when = beam.scaled(a["mjd"])
    basis = np.polynomial.chebyshev.chebvander(when, beam.ORDER - 1)
    channels = np.vstack((a["response"] * 1e-6, obs[:, 2:4].T))
    return nuisance, obs, channels, basis


def compress(a, extra=None, delay=None, keep=None, scale=None, transform=None):
    nuisance, obs, channels, basis = arrays(a)
    if extra is not None:
        nuisance = np.column_stack((nuisance, extra))
    y = a["y"] if delay is None else a["y"] - delay
    dynamic = (channels.T[:, :, None] * basis[:, None, :]).reshape(len(obs), -1)
    year = np.floor((a["mjd"] - 57405) / 365.25)
    all_rows = np.ones(len(year), bool)
    settings = {
        "main": all_rows,
        "unscaled": all_rows,
        "gbt": np.char.startswith(a["group"], "GBT_"),
    }
    settings.update({f"omit{j+1}": year != j for j in range(6)})
    out = {}
    for key, mask in settings.items():
        w = a["sigma"] if key == "unscaled" else a["sigma"] * a["weights"]
        if keep is not None:
            mask = mask & keep
        if scale is not None:
            w = w * scale
        left = nuisance[mask] / w[mask, None]
        target = np.column_stack((obs[mask], dynamic[mask], -y[mask])) / w[mask, None]
        if transform is not None:
            transform(mask, left)
            transform(mask, target)
        # An absent instrumental offset is a zero column in deletion tests.
        u, s, _ = np.linalg.svd(
            left[:, np.any(left, axis=0)]
            / np.linalg.norm(left[:, np.any(left, axis=0)], axis=0),
            full_matrices=False,
        )
        u = u[:, s > 1e-11]
        target -= u @ (u.T @ target)
        r = np.linalg.qr(target, mode="r")
        if np.linalg.matrix_rank(r[:13, :13]) != 13:
            raise ValueError("orbit degeneracy")
        baseline = r[13:, -1] @ r[13:, -1]
        if (
            extra is None
            and delay is None
            and keep is None
            and scale is None
            and transform is None
        ):
            np.testing.assert_allclose(
                baseline, archive.PROFILES[key]["chi"][1], atol=2e-6, rtol=0.0
            )
        print(key, mask.sum(), baseline, u.shape[1])
        out[key] = r
    return out


@lru_cache(maxsize=1)
def load():
    with np.load(OUTPUT) as data:
        return {k: data[k] for k in data.files}


def stat(values, r, free=0):
    # Remove the unrestricted constant DDH fit. The time-dependent model need
    # not contain that fit, so this difference can be negative.
    y = values @ r[free:].T
    return np.sum(y * y, axis=1) - r[13:, -1] @ r[13:, -1]


def calibrate(v, r, free=8):
    result = v.copy()
    result[:, :free] = (
        -v[:, free:] @ np.linalg.solve(r[:free, :free], r[:free, free:]).T
    )
    return result


if __name__ == "__main__":
    with np.load(BUILD / "arrivals.npz") as a:
        operators = compress(a)
    if OUTPUT.exists():
        for k, r in operators.items():
            np.testing.assert_allclose(
                r.T @ r, load()[k].T @ load()[k], rtol=1e-6, atol=1e-6
            )
    else:
        np.savez_compressed(OUTPUT, **operators)
