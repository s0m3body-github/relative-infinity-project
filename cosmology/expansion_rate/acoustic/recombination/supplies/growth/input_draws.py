"""Recompute the two primary cosmologies across the external calibration distribution."""

import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc

from ...evolve import Solver, controls
from .analyse import act_files, designs, galaxy_file, lens_cl, squared
from .conditioning import forecast
from .spectra import read_spectrum, spectrum


def normals(dim, seed, power):
    return ndtri(qmc.Sobol(d=dim, scramble=True, seed=seed).random_base2(power))


def predictive(rows, name, observed, seed):
    values = np.asarray([r[name] for r in rows])
    covs = np.asarray([r[name + "_cov"] for r in rows])
    mean = values.mean(axis=0)
    total = covs.mean(axis=0) + np.cov(values.T, ddof=0)
    inv = np.linalg.inv(total)
    observed_chi2 = squared(mean - observed, total)
    tails = []
    for i, (pred, cov) in enumerate(zip(values, covs, strict=True)):
        noise = normals(len(mean), seed + i, 11) @ np.linalg.cholesky(cov).T
        delta = noise + pred - mean
        sample = np.einsum("ij,jk,ik->i", delta, inv, delta)
        tails.append(float(np.mean(sample >= observed_chi2)))
    return {"mean": mean.tolist(), "chi2": observed_chi2, "tail": float(np.mean(tails))}


def generate(binary, background, work, galaxy, act, out, workers):
    engine = Solver(binary, work, threads=2)
    ins, k, window = galaxy_file(galaxy)
    lens = act_files(act)
    idx = json.loads((work / "scan-index.json").read_text())
    fid = read_spectrum(work / idx["fiducial"])
    results = {}
    for distance in ("galaxy electron", "red-giant electron"):
        names, mean, cov = controls(distance)
        lower = np.linalg.cholesky(cov)

        def run(values, names=names):
            p = dict(zip(names, map(float, values), strict=True))
            paths = [
                spectrum(engine, background, p, m, d, nonlinear=nl)
                for m, d, nl in [(1e-29, 16, False), (0, 0, False), (0, 0, True)]
            ]
            field, fixed, nl = (read_spectrum(path) for path in paths)
            one = {}
            for name, spec in [("field", field), ("fixed", fixed)]:
                fit = forecast(ins, designs(spec, fid, k, window))
                _, bands, _ = lens_cl(spec, fixed, nl, lens)
                one[name] = {
                    "desi": fit["predicted"],
                    "desi_cov": fit["measurement_cov"],
                    "act": bands,
                    "act_cov": lens["measurement_cov"],
                    "field": float(spec["field"]),
                }
            return one

        results[distance] = {}
        for seed in (291, 417):
            points = mean + normals(len(mean), seed, 5) @ lower.T
            with ThreadPoolExecutor(max_workers=workers) as pool:
                sample = list(pool.map(run, points))
            for name in ("field", "fixed"):
                subset = [s[name] for s in sample]
                entry = results[distance].setdefault(name, [])
                desc = {
                    key: predictive(
                        subset, key, np.asarray(obs["observed"]), seed * 1000
                    )
                    for key, obs in [("desi", ins), ("act", lens)]
                }
                desc.update(
                    seed=seed,
                    draws=len(points),
                    zero_field=sum(r["field"] == 0 for r in subset),
                )
                entry.append(desc)
    out.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for n in ("binary", "background", "work", "galaxy", "act", "output"):
        parser.add_argument(n, type=Path)
    parser.add_argument("--workers", type=int, default=5)
    a = parser.parse_args()
    generate(a.binary, a.background, a.work, a.galaxy, a.act, a.output, a.workers)
