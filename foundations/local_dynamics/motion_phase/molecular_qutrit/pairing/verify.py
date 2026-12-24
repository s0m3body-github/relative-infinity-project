"""Reintegrate a deposited pair and check its controls, targets and cross echo."""

import argparse
import json
from pathlib import Path
import numpy as np
from ..broadening.study import PREPARATIONS, write
from .bounds import coarsen, covariance, observations
from .indistinguishable import pulse_profile, echo_reference
from .probe import mass
from .response import MODES, CONTROLS, TARGETS


def verify(pair, grid):
    settings = pair["settings"]
    n = settings["bins"]
    kernels = np.load(grid / (settings["schedule"] + ".npz"))["response"]
    obs, band = observations()
    calc = coarsen(
        kernels[MODES.index(settings["mode"]), PREPARATIONS.index(settings["prep"])], n
    )
    pred = []
    raw_error = 0.0
    selection = pulse_profile(n, 0.0, 0.36, 0.5)
    for name in ("plus", "minus"):
        v = pair["witnesses"][name]
        mat = mass(v)
        np.testing.assert_allclose(mat.sum(axis=0), 1 / n, rtol=0, atol=2e-10)
        np.testing.assert_allclose(mat.sum(axis=1), 1 / n, rtol=0, atol=2e-10)
        assert mat.min() >= settings["background"] / n**2 - 2e-12
        if settings["echo"]:
            np.testing.assert_allclose(
                selection @ mat,
                echo_reference(n, settings.get("echo_reference", 0.0)),
                rtol=0,
                atol=2e-10,
            )
        np.testing.assert_allclose(
            covariance(n) @ mat.ravel(), settings["correlation"], atol=2e-10
        )
        y = calc.reshape(34, -1) @ mat.ravel()
        raw_error = max(raw_error, max(abs(y - v["readings"])))
        pred.append(y)
    a, b = pred
    witnesses_agree = max(abs(np.delete(a - b, 28)))
    ix = np.arange(34) != 28
    worst = max(
        np.max(abs(a[ix] - obs[ix]) / band[ix]), np.max(abs(b[ix] - obs[ix]) / band[ix])
    )
    assert worst <= 1 + 1e-8 and witnesses_agree < 2e-7 and raw_error < 2e-7
    assert (
        a[28] > a[33]
        and b[28] < b[33]
        and abs(b[28] - obs[28]) < band[28] < abs(a[28] - obs[28])
    )
    print(
        "reintegration",
        raw_error,
        "largest common-readout difference",
        witnesses_agree,
        "largest common band fraction",
        worst,
    )
    return [
        dict(
            channel=k,
            measured=y,
            repeat_band=e,
            plus=x,
            minus=z,
            plus_residual=x - y,
            minus_residual=z - y,
        )
        for k, y, e, x, z in zip(CONTROLS + TARGETS, obs, band, a, b)
    ]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pair", type=Path, required=True)
    p.add_argument("--grid", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    rows = verify(json.loads(args.pair.read_text()), args.grid)
    write(args.out, rows)
