"""Fit only the published 100 eV mixture. Numerical tools are needed only to regenerate the fit."""

import argparse
import json
from math import cos, pi, radians, sqrt
from statistics import median
import numpy as np
from scipy.optimize import brentq, minimize_scalar

from ... import readout, records
from .. import mixture
from ..channel_transfer import transfer
from . import model


def targets():
    for r, p in zip(
        mixture.measurements(),
        records.rows(mixture.HERE / "mixture_pixels.csv"),
        strict=True,
    ):
        x, y = int(p["x"]), int(p["center_y"])
        yield dict(
            r,
            pixel_lower=mixture.cross_section(x, y + 2),
            pixel_upper=mixture.cross_section(x, y - 2),
        )


def scalar_curves(data, run, kind, obs):
    short = dict(run, partials={"100.0": run["partials"]["100.0"]})
    modes = model.modes(data, short, kind)
    curves = [
        transfer.curve(short, 100, r["angle_deg"], "excitation", modes) for r in obs
    ]

    def evaluate(g):
        return np.array([c.value(g) for c in curves])

    def inverse(i, value):
        return curves[i].inverse(value)

    return evaluate, inverse, [c.coefficients[1] / 2 for c in curves]


def coulomb_curves(
    data, run, obs, orientation=1, energy=100.0, calibrate=True, maximum=1.0
):
    """Spectrally resolve the two- or three-row C C^T at each J. No strength enters the decomposition."""
    baseline = [readout.amplitudes(run, energy, r["angle_deg"])[1:] for r in obs]
    f = np.array([[z for k, z in bs] for bs in baseline])
    weights = np.array(
        [
            [
                k * (2 if i == 2 else 1) * np.array(readout.SPIN_WEIGHTS)
                for i, (k, z) in enumerate(bs)
            ]
            for bs in baseline
        ]
    )
    ki = sqrt(2 * energy / readout.HARTREE_EV)
    target = run["target"]["energies"]
    poles = []
    linear = []
    quadratic = []
    for J, row in sorted(
        data["partials"][str(float(energy))].items(), key=lambda item: int(item[0])
    ):
        J = int(J)
        b, u = model.split(data, row)
        C = np.array(row["coupling"])
        v = np.array([[complex(*r[s]) for s in (2, 3)] for r in b])
        h = np.array([[complex(*r[s]) for s in (2, 3)] for r in u])
        values, vectors = np.linalg.eigh(C @ C.T)
        proj = vectors.T @ v
        drive = vectors.T @ (C @ h)
        angular = np.zeros((len(obs), 3, len(b)), complex)
        for n, (a, j, *_) in enumerate(b):
            label = data["visible"].index(a)
            l = data["orbitals"][a][0]
            k = sqrt(ki**2 + 2 * (target[0] - target[label]))
            for m in range(l + 1):
                component = label - 1 + m
                coeff = (
                    sqrt(pi * (2 * J + 1))
                    / (1j * sqrt(ki * k))
                    * 1j ** (J - j)
                    * readout.cg(l, m, j, -m, J)
                )
                angular[:, component, n] = [
                    coeff * readout.harmonic(j, -m, cos(radians(r["angle_deg"])))
                    for r in obs
                ]
        transform = angular @ vectors
        for i, eigen in enumerate(values):
            poles.append(eigen)
            linear.append(transform[:, :, i, None] * 1j * drive[i])
            quadratic.append(transform[:, :, i, None] * (-0.5 * eigen) * proj[i])
    poles = np.array(poles)
    linear = np.array(linear).reshape(len(poles), -1)
    quadratic = np.array(quadratic).reshape(len(poles), -1)

    def evaluate(g):
        g = orientation * g
        denom = 1 + g * g * poles / 4
        delta = ((g / denom) @ linear + (g * g / denom) @ quadratic).reshape(f.shape)
        return np.sum(weights * abs(f + delta) ** 2, axis=(1, 2))

    if not calibrate:
        amplitude_bound = (
            np.sum(abs(linear), axis=0) + 2 * maximum * np.sum(abs(quadratic), axis=0)
        ).reshape(f.shape)
        return evaluate, np.sqrt(np.sum(weights * amplitude_bound**2, axis=(1, 2)))

    def derivative(g):
        g = orientation * g
        t = g * g * poles / 4
        denom = (1 + t) ** 2
        delta = (((1 - t) / denom) @ linear + (2 * g / denom) @ quadratic).reshape(
            f.shape
        )
        amp = f + ((g / (1 + t)) @ linear + (g * g / (1 + t)) @ quadratic).reshape(
            f.shape
        )
        return orientation * np.sum(
            2 * weights * (np.conj(amp) * delta).real, axis=(1, 2)
        )

    # A nonpositive derivative at zero disproves the historical increasing-branch calibration at that angle.
    # For diagnostic roots, bracket the nearest detected derivative sign change on either side.
    edges = np.linspace(-pi / 2, pi / 2, 1025)
    slopes = np.array([derivative(x) for x in edges])
    intervals = []
    for i, d in enumerate(derivative(0)):
        if d <= 0:
            intervals.append(None)
            continue
        limits = []
        for side in (-1, 1):
            start = 512
            end = start + side
            while 0 < end < 1024 and slopes[end, i] > 0:
                start = end
                end += side
            a, b = sorted((edges[start], edges[end]))
            limits.append(
                brentq(lambda g: derivative(g)[i], a, b)
                if slopes[end, i] <= 0
                else edges[end]
            )
        intervals.append(limits)

    def inverse(i, value):
        if intervals[i] is None:
            raise ValueError("Nonpositive initial slope")
        return brentq(lambda g: evaluate(g)[i] - value, *intervals[i])

    return evaluate, inverse, derivative(0).tolist()


def fit(count, data=None, *, run=None, kinds=(*model.SCALARS, "coulomb", "reversed-coulomb")):
    if data is None:
        data = model.material(count)
    if run is None:
        run = model.collision(count)
    obs = list(targets())
    out = {}
    for kind in kinds:
        fn, invert, slopes = (
            coulomb_curves(data, run, obs, -1 if kind == "reversed-coulomb" else 1)
            if kind.endswith("coulomb")
            else scalar_curves(data, run, kind, obs)
        )
        roots = []
        for i, r in enumerate(obs):
            row = dict(angle_deg=r["angle_deg"], slope=slopes[i])
            for k in ("lower", "observed", "upper", "pixel_lower", "pixel_upper"):
                try:
                    row[k] = float(invert(i, r[k]))
                except ValueError:
                    row[k] = None
            roots.append(row)
        med = {}
        for k in ("lower", "observed", "upper", "pixel_lower", "pixel_upper"):
            values = [r[k] for r in roots]
            med[k] = median(values) if all(v is not None for v in values) else None

        def objective(g):
            return sum(
                mixture.signed_error(v, r) ** 2 for v, r in zip(fn(g), obs, strict=True)
            )

        grid = np.linspace(-1.0, 1.0, 2049)
        scores = np.array([objective(g) for g in grid])
        candidates = [(-1.0, scores[0]), (0.0, scores[1024]), (1.0, scores[-1])]
        for i in range(1, len(grid) - 1):
            if scores[i - 1] >= scores[i] <= scores[i + 1]:
                fit = minimize_scalar(
                    objective,
                    bounds=(grid[i - 1], grid[i + 1]),
                    method="bounded",
                    options={"xatol": 1e-13},
                )
                candidates.append((float(fit.x), float(fit.fun)))
        best, score = min(candidates, key=lambda pair: pair[1])
        out[kind] = dict(
            roots=roots,
            historical=med,
            joint=best,
            summed_squared_bars=score,
            mesh_best=float(grid[np.argmin(scores)]),
            half_mesh_best=float(grid[::2][np.argmin(scores[::2])]),
            extrema=candidates,
            zero_and_limits=[float(scores[t]) for t in (0, 1024, 2048)],
            fitted_predictions=fn(best).tolist(),
        )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("count", type=int)
    p.add_argument("--checkpoints", type=model.Path)
    args = p.parse_args()
    data = None
    if args.checkpoints:
        from . import capture

        capture.generate.initialize(
            capture.configuration(args.count, args.checkpoints, 1)
        )
        data = capture.read_sectors(
            args.count, args.checkpoints / f"open-{args.count}", [100.0]
        )
    (model.DATA / f"fit{args.count}.json").write_text(
        json.dumps(fit(args.count, data), indent=2, allow_nan=False) + "\n"
    )
