"""Independently replay saved positive distributions and every measured native signal."""

import argparse
import json
from pathlib import Path
import numpy as np
from ..broadening.study import write
from ..pairing import bounds, echo, probe
from ..pairing.indistinguishable import echo_reference, pulse_profile
from .archive import KEY, OTHER, channels, data_vectors


def run(grid, pairs, out):
    keys = channels()
    ys, bs = data_vectors(keys)
    i, j = keys.index(KEY), keys.index(OTHER)
    ids = np.delete(np.arange(len(keys)), i)
    rows = []
    for corr in (0.0, 0.75):
        pair = json.loads((pairs / f"twins-{corr}.json").read_text())
        with np.load(grid / (pair["schedule"] + ".npz")) as file:
            z = file["data"][file["modes"].tolist().index(pair["mode"]), 1]
        m1, m2 = [probe.mass(pair["witnesses"][sign]) for sign in ("plus", "minus")]
        n = len(m1)
        p, q = [np.einsum("kij,ij->k", z, m) for m in (m1, m2)]
        if not (p[i] > p[j] and q[i] < q[j]):
            raise ArithmeticError("Opposite route orderings were lost on replay")
        if pair.get("anchor_b") and max(abs(v[j] - ys[j]) for v in (p, q)) > 1e-8:
            raise ArithmeticError("Common B differs from the measured centre")
        if np.max(abs(p[ids] - q[ids])) > 1e-8:
            raise ArithmeticError("Grid refinement separates the common controls")
        for m, v in ((m1, p), (m2, q)):
            if (
                np.max(abs((v[ids] - ys[ids]) / bs[ids])) > 1
                or abs(bounds.covariance(n) @ m.ravel() - corr) > 1e-8
                or m.min() < 0
                or max(abs(m.sum(axis=0) - 1 / n)) > 1e-8
                or max(abs(m.sum(axis=1) - 1 / n)) > 1e-8
                or max(
                    abs(pulse_profile(n, 0.0, 0.36, 0.5) @ m - echo_reference(n, corr))
                )
                > 1e-8
            ):
                raise ArithmeticError("Inconsistent saved crystal")
        print(
            corr,
            "A+,A-,B+",
            p[i],
            q[i],
            p[j],
            "gaps",
            p[i] - p[j],
            q[i] - q[j],
            "max common difference",
            max(abs(p[ids] - q[ids])),
            "max band fraction",
            max(np.max(abs((v[ids] - ys[ids]) / bs[ids])) for v in (p, q)),
        )
        for k, label in enumerate(keys):
            rows.append(
                dict(
                    correlation=corr,
                    channel="/".join(label),
                    held_out=k == i,
                    observed=ys[k],
                    allowance=bs[k],
                    plus=p[k],
                    minus=q[k],
                    plus_minus_observed=p[k] - ys[k],
                    minus_minus_observed=q[k] - ys[k],
                )
            )
        dest = out / ("echo-" + str(corr))
        dest.mkdir(exist_ok=True, parents=True)
        echo.run(pair, dest)
    write(out / "twins_replay.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("grid", "pairs", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    args = p.parse_args()
    run(args.grid, args.pairs, args.out)
