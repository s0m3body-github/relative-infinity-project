"""Profile actual eclipse counts with a prospective two-velocity measurement."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
from pathlib import Path

from . import geometry as g
from .uncertainty import inputs

TARGETS = (
    305.0,
    309.0,
    312.0,
    315.25,
    318.43147,
    321.0,
    331.1,
    346.33479,
    350.0,
    354.0,
    358.0,
)


def one(spec, out, case):
    k, sd1, sd2 = spec
    archive, data = inputs(out, case)
    data.rv_sd = sd1
    var = archive["configuration"]
    v = (k, sd2) if sd2 else None
    # Without a new spectrum only the Roche brightness model constrains K2.
    opt = g.fit(
        data,
        None,
        var,
        [*archive["best"]["theta"], k if v else archive["best"]["k2"]],
        velocity=v,
    )
    clock = {
        law: g.witness(data, None, var, opt, law, velocity=v)
        for law in ("reference", "candidate", "quarter")
    }
    return dict(
        target_kms=k if v else None,
        prospective_sd_kms=sd2,
        primary_sd_kms=sd1,
        optical=opt,
        clock=clock,
    )


def run(out, case, workers):
    specs = [(k, sd, 2.0) for k in TARGETS for sd in (5.0, 1.0)] + [(331.1, 5.0, 0.0)]
    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(partial(one, out=out, case=case), specs))
    (out / (case + "-design.json")).write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument(
        "--case",
        choices=("roche", "free_modulation", "gravity_darkening"),
        required=True,
    )
    p.add_argument("--workers", type=int, default=4)
    a = p.parse_args()
    run(a.out, a.case, a.workers)
