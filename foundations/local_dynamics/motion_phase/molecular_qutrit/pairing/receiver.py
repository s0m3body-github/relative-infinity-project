"""Audit signed Fourier readings on the deposited preparation traces."""

import argparse
from pathlib import Path
import numpy as np
from .. import records
from ..broadening import cross_echo
from ..broadening.study import write

LABELS = ("0011", "0110_Re", "0110_Im", "1122")


def load():
    observed = records.echoes()[records.folder("01", "initial")]
    channels = [cross_echo.trace(k) for k in LABELS]
    for t, _ in channels:
        np.testing.assert_equal(t, channels[0][0])
    return (
        channels[0][0],
        np.array([y for _, y in channels]),
        np.array([float(observed[k][0]) for k in LABELS]),
    )


def project(q, values):
    # The strong 0–1 trace sets the reference phase and scale.
    return (q / q[2]).real * values[2]


def run(out):
    t, y, observed = load()
    rows = []
    splits = []
    for baseline in ("raw", "late"):
        values = y if baseline == "raw" else y - y[:, t > 6].mean(axis=1, keepdims=True)
        for name, mask in (("full", t >= 0), ("central", abs(t - 2.5) <= 1.25)):
            q = values[:, mask].sum(axis=1)
            aligned = project(q, observed)
            for i, k in enumerate(LABELS):
                rows.append(
                    dict(
                        baseline=baseline,
                        window=name,
                        channel=k,
                        scalar=observed[i],
                        n=mask.sum(),
                        real=q[i].real,
                        imag=q[i].imag,
                        gain_from_magnitude=observed[i] / abs(q[i]),
                        magnitude_prediction=abs(q[i] / q[2]) * observed[2],
                        signed_prediction=aligned[i],
                    )
                )
            # Two real gain/phase parameters for three scalars at 333 MHz.
            design = np.array((q[:3].real, q[:3].imag)).T
            for reserved in range(3):
                train = [j for j in range(3) if j != reserved]
                fit = np.linalg.solve(design[train], observed[train])
                splits.append(
                    dict(
                        baseline=baseline,
                        window=name,
                        held_out=LABELS[reserved],
                        measured=observed[reserved],
                        prediction=design[reserved] @ fit,
                        gain=np.linalg.norm(fit),
                        condition=np.linalg.cond(design[train]),
                    )
                )
    write(out / "receiver.csv", rows)
    write(out / "receiver_holdout.csv", splits)
    # Exhaustive rectangular windows enclosing the strong echo peak, with a
    # common complex gain on 0–1 with unknown magnitude and phase.
    # This diagnostic profiles one left-out scalar. It cannot identify a gate.
    candidates = []
    peak = np.argmax(abs(y[2]))
    for baseline in ("raw", "late"):
        z = y if baseline == "raw" else y - y[:, t > 6].mean(axis=1, keepdims=True)
        cumulative = np.c_[np.zeros(len(z)), np.cumsum(z, axis=1)]
        for left in range(peak + 1):
            rights = np.arange(peak + 1, len(t) + 1)
            rights = rights[rights - left >= 32]
            q = cumulative[:, rights] - cumulative[:, left, None]
            x = q[:3].real
            b = q[:3].imag
            det = x[1] * b[2] - x[2] * b[1]
            good = abs(det) > 1e-10
            a = (observed[1] * b[2] - observed[2] * b[1]) / det
            c = (x[1] * observed[2] - x[2] * observed[1]) / det
            residual = abs(a * x[0] + c * b[0] - observed[0])
            for j in np.flatnonzero(good):
                candidates.append(
                    (
                        baseline,
                        float(residual[j]),
                        int(left),
                        int(rights[j] - 1),
                        int(rights[j] - left),
                    )
                )
    for base in ("raw", "late"):
        subset = sorted((r for r in candidates if r[0] == base), key=lambda r: r[1])
        print(
            base,
            "scanned",
            len(subset),
            "best",
            subset[0],
            "within 1 archived unit",
            sum(v[1] <= 1 for v in subset),
        )
    print("Archive units", observed)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/molecular-pairing"))
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    run(args.out)
