"""Diagnose A on input 12 after using the 24 controls and nine other readings."""

import argparse
from pathlib import Path
import numpy as np
from scipy import sparse
from .bounds import Pairings, coarsen
from ..broadening.study import PREPARATIONS, write


def run(grid, out):
    source = np.load(grid / "center-0.54.npz")["response"][0]
    rows = []
    for n in (32, 64):
        for prep, z in zip(PREPARATIONS, source):
            for r in (None, 0.0, 0.75):
                for ctl in ("bands", "centres"):
                    for tar in ("bands", "centres"):
                        lp = Pairings(n, coarsen(z, n), r)
                        keep = np.arange(34) != 28
                        mat = lp.response[keep]
                        y = lp.y[keep]
                        scale = np.r_[
                            np.full(24, ctl == "bands"), np.full(10, tar == "bands")
                        ][keep]
                        err = lp.band[keep] * scale
                        fixed = err == 0
                        if fixed.any():
                            lp.eq = sparse.vstack([lp.eq, mat[fixed]], format="csr")
                            lp.rhs = np.r_[lp.rhs, y[fixed]]
                        ub = np.r_[mat[~fixed], -mat[~fixed]]
                        limit = np.r_[y[~fixed] + err[~fixed], -y[~fixed] + err[~fixed]]
                        if not len(limit):
                            ub = np.zeros((1, n * n))
                            limit = np.zeros(1)
                        f = lp.response[28] - lp.response[33]
                        lo = lp.solve(f, ub, limit)
                        hi = lp.solve(-f, ub, limit) if lo is not None else None
                        rows.append(
                            dict(
                                bins=n,
                                prep=prep,
                                correlation="free" if r is None else r,
                                control=ctl,
                                other_nine=tar,
                                min_gap="" if lo is None else lo.fun,
                                max_gap="" if hi is None else -hi.fun,
                            )
                        )
    write(out / "remaining.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grid", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    run(args.grid, args.out)
