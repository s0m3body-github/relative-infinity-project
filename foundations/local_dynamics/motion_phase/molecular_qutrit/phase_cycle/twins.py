"""Find two crystals whose entire 83-reading control vectors agree."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from ..pairing.indistinguishable import freeze_cross_echo
from ..broadening.study import write
from .archive import KEY, OTHER, channels, data_vectors, transport


def run(grid, out, corr, anchor_b):
    keys = channels()
    ys, bs = data_vectors(keys)
    i = keys.index(KEY)
    ids = np.delete(np.arange(len(keys)), i)
    with np.load(grid / "center-1.08.npz") as data:
        z = data["data"][data["modes"].tolist().index("window-late"), 1]
    n = z.shape[-1]
    z = z.reshape(len(keys), -1)
    lp = transport(n, z, keys, corr)
    freeze_cross_echo(lp, corr)
    c = z[ids]
    gap = z[i] - z[keys.index(OTHER)]
    equal = sparse.vstack(
        [sparse.block_diag([lp.eq, lp.eq]), sparse.csr_matrix(np.c_[c, -c])]
    )
    eq = sparse.hstack([equal, sparse.csr_matrix((equal.shape[0], 1))], format="csr")
    rhs = np.r_[lp.rhs, lp.rhs, np.zeros(len(c))]
    if anchor_b:
        eq = sparse.vstack(
            [eq, np.r_[z[keys.index(OTHER)], np.zeros(n * n + 1)]], format="csr"
        )
        rhs = np.r_[rhs, ys[keys.index(OTHER)]]
    ub = sparse.block_diag([np.r_[c, -c], sparse.csr_matrix((0, n * n + 1))])
    zero = np.zeros(n * n)
    ub = sparse.vstack(
        [ub, np.r_[-gap, zero, 1.0], np.r_[zero, gap, 1.0]], format="csr"
    )
    # Slightly interior margins permit independent higher-order reintegration.
    limit = np.r_[ys[ids] + 0.995 * bs[ids], -ys[ids] + 0.995 * bs[ids], 0.0, 0.0]
    floor = 0.001 / n**2
    res = linprog(
        np.r_[zero, zero, -1.0],
        A_ub=ub,
        b_ub=limit,
        A_eq=eq,
        b_eq=rhs,
        bounds=[(floor, None)] * (2 * n * n) + [(None, None)],
        method="highs",
        options={
            "dual_feasibility_tolerance": 1e-8,
            "primal_feasibility_tolerance": 1e-8,
        },
    )
    if not res.success:
        raise RuntimeError(res.message)
    w1, w2 = np.split(res.x[:-1], 2)
    if (
        max(
            np.max(abs(eq @ res.x - rhs)),
            np.max(ub @ res.x - limit),
            floor - min(res.x[:-1]),
        )
        > 2e-7
    ):
        raise ArithmeticError("Inaccurate joint solve")
    tag = str(corr)
    crystals = {}
    for w, sign in ((w1, "plus"), (w2, "minus")):
        r, cidx = np.nonzero(w.reshape(n, n) > floor + 1e-12)
        crystals[sign] = dict(
            n=n,
            background=0.001,
            entries=list(
                zip(
                    r.tolist(),
                    cidx.tolist(),
                    (w.reshape(n, n)[r, cidx] - floor).tolist(),
                )
            ),
        )
    (out / ("twins-" + tag + ".json")).write_text(
        json.dumps(
            dict(
                schedule="center-1.08",
                mode="window-late",
                prep="pulses",
                anchor_b=anchor_b,
                correlation=corr,
                witnesses=crystals,
            ),
            indent=1,
        )
        + "\n"
    )
    print(tag, res.x[-1], z[i] @ w1, z[i] @ w2, z[keys.index(OTHER)] @ w1, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grid", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--corr", type=float, required=True)
    p.add_argument("--anchor-b", action="store_true")
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    run(args.grid, args.out, args.corr, args.anchor_b)
