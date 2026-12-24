"""Transfer clock-sign examples to the two survey windows at fixed external inputs."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

from ...evolve import Solver, controls
from .. import oscillator
from ..fit_oscillator import fit
from .analyse import act_files, designs, galaxy_file, lens_cl, squared
from .conditioning import forecast
from .spectra import columns, read_spectrum, spectrum


def run(binary, background, work, galaxy, act, output, workers):
    engine = Solver(binary, work, threads=3)
    idx = json.loads((work / "scan-index.json").read_text())
    fid = read_spectrum(work / idx["fiducial"])
    ins, k, w = galaxy_file(galaxy)
    lens = act_files(act)
    mass, d = 1e-29, 16

    def params(label):
        names, mean, cov = controls(label)
        if label == "red-giant electron":
            # A post-score compatibility example, one external Cholesky step.
            mean = mean - np.linalg.cholesky(cov)[:, names.index("a002")]
        return dict(zip(names, map(float, mean), strict=True))

    def solve(job, refined):
        p, row = job
        paths = [
            spectrum(engine, background, p, m, c, r, nonlinear=nl, refined=refined)
            for m, c, r, nl in [
                (mass, d, row, False),
                (0, 0, None, False),
                (0, 0, None, True),
            ]
        ]
        spec, baseline, corrected = (read_spectrum(f) for f in paths)
        des = forecast(ins, designs(spec, fid, k, w))
        _, bands, _ = lens_cl(spec, baseline, corrected, lens)
        x, v = columns(paths[0].parent / "out_background.dat", ["phi_scf", "phi'_scf"])[
            :, -1
        ]
        drift = (
            -d
            * x
            * v
            / (1 + d * x * x / 2)
            * 299792458.0
            / oscillator.MPC_M
            * oscillator.YEAR_S
        )
        return {
            "inputs": p,
            "acoustic_target_Mpc": 100 * p["hrd"] / p["H0"],
            "r_drag_Mpc": float(spec["rdrag"]),
            "clock_1e17_per_year": drift * 1e17,
            "tabulated_clock_1e17_per_year": row["clock_drift_yr"] * 1e17,
            "desi": des["predicted"],
            "act": bands,
            "desi_chi2": squared(
                np.subtract(des["predicted"], ins["observed"]), des["measurement_cov"]
            ),
            "act_chi2": squared(
                np.subtract(bands, lens["observed"]), lens["measurement_cov"]
            ),
        }

    report = {}
    for label in ("galaxy electron", "red-giant electron"):
        p = params(label)
        hs = (
            [73.4905, 73.4910]
            if label == "galaxy electron"
            else [round(p["H0"] + 0.0005 * i, 6) for i in range(-40, 41)]
        )
        inputs = [{**p, "H0": h} for h in hs]
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = list(
                pool.map(
                    fit,
                    [
                        (background, work / "drag", q, mass, d, 1024, 0.16)
                        for q in inputs
                    ],
                )
            )
        scan = [
            {"H0": h, "clock_1e17_per_year": row["clock_drift_yr"] * 1e17}
            for h, row in zip(hs, rows, strict=True)
        ]
        if label == "galaxy electron":
            pick = (0, 1)
        else:
            pos = [
                i for i, v in enumerate(scan) if 0.15 < v["clock_1e17_per_year"] < 2.8
            ]
            neg = [
                i for i, v in enumerate(scan) if -6.5 < v["clock_1e17_per_year"] < -0.15
            ]
            pick = min(
                product(pos, neg),
                key=lambda ix: (
                    abs(hs[ix[0]] - hs[ix[1]]),
                    sum(abs(hs[i] - p["H0"]) for i in ix),
                ),
            )

        def compare_pair(first, second):
            entry = {}
            for refined in (False, True):
                pair = [solve(job, refined) for job in (first, second)]
                distance = {
                    name: squared(np.subtract(pair[0][name], pair[1][name]), cov) ** 0.5
                    for name, cov in [
                        ("desi", ins["conditional_cov"]),
                        ("act", lens["measurement_cov"]),
                    ]
                }
                if refined:
                    entry["refined"] = {"pair": pair, "distance": distance}
                else:
                    entry.update(pair=pair, distance=distance)
            return entry

        group = {"scan": scan, **compare_pair(*[(inputs[i], rows[i]) for i in pick])}
        if label == "red-giant electron":
            # Selected after the 81-point clock scan to differ by over two clock errors.
            wide = [hs.index(h) for h in (70.4005, 70.4045)]
            group["separated_clocks"] = compare_pair(
                *[(inputs[i], rows[i]) for i in wide]
            )
        report[label] = group
    output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for n in ("binary", "background", "work", "galaxy", "act", "output"):
        parser.add_argument(n, type=Path)
    parser.add_argument("--workers", type=int, default=5)
    a = parser.parse_args()
    run(a.binary, a.background, a.work, a.galaxy, a.act, a.output, a.workers)
