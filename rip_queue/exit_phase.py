"""Explore reciprocal phase shifts of excited hydrogen exits, preserving each flux."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from quantum.electron_current.collision_light import readout
from .backward_comparison import intervals
from .g_return import polarimeter
from .phase_memory import HELD, reference_mask
from .return_bounds import angular_columns


def rotate(run, energy, names, phases):
    """On the full matrix this is D S D with identity on the incident channel."""
    key = str(float(energy))
    partials = dict(run["partials"][key])
    seen = set()
    for (j, label, ell, spin), phase in zip(names, phases, strict=True):
        if label not in (1, 2) or spin not in (0, 1) or not np.isfinite(phase):
            raise ValueError("An excited exit and a finite real phase are required")
        if (j, label, ell, spin) in seen:
            raise ValueError("Repeated exit")
        seen.add((j, label, ell, spin))
        block = partials[str(j)]
        cols = list(block["columns"])
        (i,) = [i for i, col in enumerate(cols) if tuple(col[:2]) == (label, ell)]
        col = cols[i] = list(cols[i])
        z = complex(*col[2 + spin]) * np.exp(1j * float(phase))
        col[2 + spin] = [float(z.real), float(z.imag)]
        partials[str(j)] = dict(block, columns=cols)
    return dict(run, partials={**run["partials"], key: partials})


def projection(names, family, shared=False):
    def group(j, a, ell, spin):
        branch = 0 if a == 1 else ell - j
        if shared:
            j = 0
        return {
            "common": (j,),
            "orbital": (j, a),
            "branch": (j, branch),
            "split": (j, a, spin),
            "spin": (j, branch, spin),
            "smooth": (branch,),
        }[family]

    keys = [group(*name) for name in names]
    units = sorted(set(keys))
    matrix = np.eye(len(units))[[units.index(k) for k in keys]]
    if family == "smooth":
        j = np.array([name[0] for name in names], float)
        t = 2 * (j - min(j)) / (max(j) - min(j)) - 1
        matrix = np.hstack(
            [matrix * v[:, None] for v in np.polynomial.chebyshev.chebvander(t, 3).T]
        )
    return matrix


def sine_profiles(names, family, last, order, energy=HELD, law="constant"):
    """Finite angular momentum support. The continuation vanishes at J=last+1."""
    if not 1 <= order <= last + 1:
        raise ValueError("Out of range angular basis")
    units = projection(names, family, shared=True)
    speed = np.sqrt(HELD / energy)
    position, duration = {
        "constant": (1.0, 1.0),
        "impact": (speed, 1.0),
        "transit": (speed, speed),
    }[law]
    j = position * (1 + np.array([name[0] for name in names]))
    t = np.where(j < last + 2, np.pi * j / (last + 2), 0.0)
    return duration * np.hstack(
        [units * np.sin(n * t[:, None]) for n in range(1, order + 1)]
    )


class PhaseFit:
    def __init__(
        self, run, rows, first, last, family, order=0, energy=HELD, law="constant"
    ):
        raw = polarimeter(run) if energy == HELD else []
        self.rows = rows
        self.channels = (
            "excitation",
            "two_s",
            "two_p",
            "s_over_p",
            "lam",
            "real",
            "imag",
            "P1",
            "P2",
            "P3",
            "elastic",
        )
        self.angles = sorted({r["angle"] for r in rows + raw})
        self.ix = (
            [self.angles.index(r["angle"]) for r in rows + raw],
            [self.channels.index(r["channel"]) for r in rows + raw],
        )
        table = [readout.amplitudes(run, energy, a) for a in self.angles]
        self.speed = np.array([[s for s, _ in row] for row in table])
        self.base = np.array([[v for _, v in row] for row in table])
        cols, self.names = angular_columns(
            energy, self.angles, self.speed, range(first, last + 1)
        )
        self.phase = (
            sine_profiles(self.names, family, last, order, energy, law)
            if order
            else projection(self.names, family)
        )
        self.size = self.phase.shape[1]
        exits = {}
        for j in range(first, last + 1):
            for a, ell, s, t, _ in run["partials"][str(float(energy))][str(j)][
                "columns"
            ]:
                for spin, value in enumerate((s, t)):
                    exits[j, a, ell, spin] = complex(*value)
        self.basis = (cols * np.array([exits[k] for k in self.names])).reshape(
            -1, len(self.names)
        )
        self.obs = np.array(
            [r["data"]["observed"] for r in rows] + [r["observed"] for r in raw]
        )
        lo, hi = intervals(rows)
        widths = [2 * r["sigma"] for r in raw]
        self.above = np.r_[hi - self.obs[: len(rows)], widths]
        self.below = np.r_[self.obs[: len(rows)] - lo, widths]
        self.mask = np.r_[
            reference_mask(rows),
            np.array([abs(r["reference_sigma"]) <= 2 for r in raw], bool),
        ]
        self.row_angles = np.array([r["angle"] for r in rows + raw])

    def evaluate(self, x):
        z = np.exp(1j * (self.phase @ x))
        a = self.base + (self.basis @ (z - 1)).reshape(self.base.shape)
        da = (self.basis @ ((1j * z[:, None]) * self.phase)).reshape(*a.shape, -1)
        return self.detector(a, da)

    def detector(self, a, da):
        """Evaluate the same intensity and polarization data for any amplitude map."""
        weights = readout.SPIN_WEIGHTS
        norm = (abs(a) ** 2 @ weights) * self.speed
        deriv = (
            2
            * np.einsum("acs,acsn,s->acn", a.conj(), da, weights).real
            * self.speed[..., None]
        )
        _, s, p0, p1 = norm.T
        _, ds, d0, d1 = np.moveaxis(deriv, 1, 0)
        p, dp = p0 + 2 * p1, d0 + 2 * d1
        c = ((a[:, 3] * a[:, 2].conj()) @ weights) * self.speed[:, 3]
        dc = (
            np.einsum(
                "asn,s->an",
                da[:, 3] * a[:, 2, :, None].conj() + a[:, 3, :, None] * da[:, 2].conj(),
                weights,
            )
            * self.speed[:, 3, None]
        )
        # Compose the published cone inversion with the Stokes definitions.
        # 3*(25.72+2.808*p1) - .936*(9*p1+3) is constant.
        v, dv = 2 * p0 - p, 2 * d0 - dp
        h, dh = 25.72 * p + 2.808 * v, 25.72 * dp + 2.808 * dv
        k = 3 * 25.72 - 0.936 * 3
        scale2, scale3 = -2 * k / 6.295, 14 * k / 18.59

        def ratio(n, dn, den=p, dd=dp):
            value = n / den
            return value, (dn - value[:, None] * dd) / den[:, None]

        entries = [
            (s + p, ds + dp),
            (s, ds),
            (p, dp),
            ratio(s, ds),
            ratio(p0, d0),
            ratio(c.real, dc.real),
            ratio(c.imag, dc.imag),
            ratio(9 * v + 3 * p, 9 * dv + 3 * dp, h, dh),
            ratio(scale2 * c.real, scale2 * dc.real, h, dh),
            ratio(scale3 * c.imag, scale3 * dc.imag, h, dh),
            (norm[:, 0], deriv[:, 0]),
        ]
        return tuple(
            np.stack(column, axis=1)[self.ix] for column in zip(*entries, strict=True)
        )

    def training_mask(self, panel):
        mask = self.mask.copy()
        withheld = {
            "hold-ends": (10, 140),
            "hold-forward": (10,),
            "hold-backward": (140,),
        }
        if panel in withheld:
            mask &= ~np.isin(self.row_angles, withheld[panel])
        elif panel.startswith("angle-"):
            angle = int(panel.removeprefix("angle-"))
            if angle not in self.row_angles:
                raise ValueError(panel)
            mask &= self.row_angles != angle
        elif panel == "joint":
            mask[: len(self.rows)] |= [r["angle"] == 140 for r in self.rows]
        elif panel != "all":
            raise ValueError(panel)
        return mask

    def residual(self, x):
        y, jac = self.evaluate(x)
        widths = np.where(y >= self.obs, self.above, self.below)
        return (y - self.obs) / widths, jac / widths[:, None]

    def fit(self, seed, panel):
        mask = self.training_mask(panel)
        x = optimize([(self, mask)], seed)
        err, _ = self.residual(x)
        ok = abs(err) <= 1
        return dict(
            panel=panel,
            seed=seed,
            coefficients=x.tolist(),
            loss=float(max(abs(err[mask]))),
            train=int(mask.sum()),
            passes=int(ok[mask].sum()),
            norm=float(np.linalg.norm(self.phase @ x)),
            priority=int(ok[self.mask].sum()),
            total=int(self.mask.sum()),
            detector=int(ok[: len(self.rows)][self.mask[: len(self.rows)]].sum()),
        )


def optimize(beams, seed, start=None):
    size = beams[0][0].size
    if start is None:
        start = (
            np.zeros(size)
            if not seed
            else np.random.default_rng(seed).normal(0, (0.05, 0.2, 0.5)[seed % 3], size)
        )

    @lru_cache(maxsize=1)
    def objective(key):
        residuals, derivatives = [], []
        for model, mask in beams:
            err, jac = model.residual(np.array(key))
            residuals.append(np.sign(err[mask]) * np.maximum(abs(err[mask]) - 0.98, 0))
            derivatives.append(jac[mask] * (abs(err[mask]) > 0.98)[:, None])
        return np.concatenate(residuals), np.vstack(derivatives)

    return least_squares(
        lambda x: objective(tuple(x))[0],
        start,
        jac=lambda x: objective(tuple(x))[1],
        max_nfev=300,
    ).x


@lru_cache(maxsize=16)
def prepare(path, first, last, family, order=0):
    data = json.loads(path.read_bytes())
    return PhaseFit(data["run"], data["rows"], first, last, family, order)


def trial(args):
    path, first, last, family, seed, panel, order = args
    result = prepare(path, first, last, family, order).fit(seed, panel)
    return dict(first=first, last=last, family=family, order=order, **result)


def tasks(path, shard, repeats):
    for first, last in (
        (0, 4),
        (0, 8),
        (3, 8),
        (0, 12),
        (3, 12),
        (5, 16),
        (0, 16),
        (0, 24),
    ):
        for family in ("common", "orbital", "branch", "smooth", "spin"):
            for seed in range(shard, repeats, 2):
                for panel in ("all", "hold-ends"):
                    yield path, first, last, family, seed, panel, 0


def profiles(path, shard, repeats, single=False):
    panels = (
        ("hold-forward", "hold-backward") if single else ("all", "joint", "hold-ends")
    )
    for last in (24, 28, 32, 40, 48, 64):
        for order in (1, 2, 3, 4, 5, 6, 8):
            for family in ("branch", "split", "spin"):
                for seed in range(shard, repeats, 2):
                    for panel in panels:
                        yield path, 0, last, family, seed, panel, order


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("shard", type=int, choices=(0, 1))
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--repeats", type=int, default=16)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--profiles", action="store_true")
    group.add_argument("--single", action="store_true")
    args = parser.parse_args()
    with args.output.open("x") as stream, ProcessPoolExecutor(args.workers) as pool:
        params = args.inputs, args.shard, args.repeats
        batches = (
            profiles(*params, single=args.single)
            if args.profiles or args.single
            else tasks(*params)
        )
        for item in pool.map(trial, batches):
            print(json.dumps(item, allow_nan=False), file=stream, flush=True)


if __name__ == "__main__":
    main()
