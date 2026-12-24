"""Generate excitation data for testing the 54.4 eV mixture across energies."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from . import pattern_bounds as pb
from . import pattern_spin as ps
from . import pattern_sweep as sw
from .data import sha

SIZES = {100: 25, 50: 28, 54: 14}


class Sums:
    def __init__(self, folder, extra, n, e):
        self.e = e
        js = range(1, 17) if extra else sw.ar.laws.SECTORS
        w = self.packets = pb.packets(folder, extra, n, e, js)
        self.d = d = sw.ar.laws.rp.basis(sw.ar.laws.donors.INPUT, f"{n}-{e:g}", max(js))
        self.ix = d.ix[0][: SIZES[e]]
        if any(r["channel"] != "excitation" for r in d.rows[: SIZES[e]]):
            raise ValueError("Unexpected excitation panel")
        cols, names = sw.ar.laws.angular_columns(e, d.angles, d.speed, js)
        self.columns = cols[:, 1:, :, :]
        idx = {
            j: {tuple(pair): k for k, pair in enumerate(data["labels"])}
            for j, data in w.items()
        }
        self.keys = [(j, s, idx[j][w[j]["visible"][a], l]) for j, a, l, s in names]
        partials = sw.ar.laws.rp.source(sw.ar.laws.donors.INPUT)[f"{n}-{e:g}"]["run"][
            "partials"
        ][str(float(e))]
        for j in js:
            for a, l, s, t, _ in partials[str(j)]["columns"]:
                k = idx[j][w[j]["visible"][a], l]
                np.testing.assert_allclose(
                    w[j]["start"][:, k],
                    np.array([complex(*s), complex(*t)]) + int(a == 0),
                    atol=1e-8,
                    rtol=0,
                )

    def batch(self, law, strengths):
        delta, _ = sw.changes(
            self.packets, sw.kernels(law, self.e, self.packets), strengths
        )
        z = np.stack([delta[j][:, s, k] for j, s, k in self.keys], axis=1)
        amp = self.d.base[:, 1:] + np.einsum(
            "ijks,bs->bijk", self.columns, z, optimize=True
        )
        y = (
            abs(amp) ** 2
            * self.d.speed[:, 1:, None]
            * np.array(sw.ar.laws.readout.SPIN_WEIGHTS)
        )
        return (
            (y[:, self.ix] * np.array([1, 1, 2])[:, None])
            .sum(axis=2)
            .transpose(0, 2, 1)
        )


def init(folder, extra, n):
    global models
    models = [Sums(folder, extra, n, e) for e in SIZES]


def run(i):
    return np.concatenate([m.batch(sw.LAWS[i], ps.GRID) for m in models], axis=-1)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("extra", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("n", type=int)
    p.add_argument("workers", type=int)
    args = p.parse_args()
    with ProcessPoolExecutor(
        solver_workers(args.workers),
        initializer=init,
        initargs=(args.folder, args.extra, args.n),
    ) as pool:
        result = list(pool.map(run, ps.SHARED))
    np.savez_compressed(
        args.out,
        values=np.array(result),
        ids=ps.SHARED,
        grid=ps.GRID,
        n=args.n,
        source=sha(__file__),
    )
