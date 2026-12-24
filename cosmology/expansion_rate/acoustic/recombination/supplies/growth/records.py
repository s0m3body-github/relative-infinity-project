"""Score the DESI galaxy and ACT lensing readings from the archived transfer spectra."""

import csv
import gzip
import json
import sys
from pathlib import Path

from simulator.comparison import Reading, Score, paired_report

from ....distances import squared_residual
from .conditioning import forecast, product

MODELS = ("high/1e-29-d16", "high/fixed")
LIMIT = 18.3070380533


ARCHIVE = Path(__file__).with_name("forecasts.json.gz")


def archive(path=ARCHIVE):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def compare(detector):
    data = archive()
    obs = data["observations"][detector]
    if detector == "desi":
        case = "desi-electron-field-growth"
        source = "DESI DR1 LRG at redshift 0.510, two rotated power multipoles, ten reserved long-wavelength bins."
        unit = "10^4 (Mpc/h)^3"
        labels = [
            f"ell={ell}, k={k:.5f} h/Mpc"
            for ell, k in zip(obs["ell"], obs["k"], strict=True)
        ]
    else:
        case = "act-electron-field-lensing"
        source = "ACT DR6 v1.2 ACT-only baseline convergence spectrum, ten bands with primary-CMB response marginalized."
        unit = "10^7 C_ell(kappa kappa)"
        labels = [f"effective L={ell:.1f}" for ell in obs["ell"]]
    observations = [
        Reading(*row)
        for row in zip(labels, obs["observed"], obs["errors"], strict=True)
    ]

    def score(name):
        raw = data["primary"][name]
        if detector == "desi":
            fit = forecast(obs, raw["templates"])
            pred, cov = fit["predicted"], fit["measurement_cov"]
        else:
            pred, cov = product(obs["window"], raw["clkk"]), obs["measurement_cov"]
        external = raw[detector + "_external_cov"]
        total = [
            [v + u for v, u in zip(row, ext, strict=True)]
            for row, ext in zip(cov, external, strict=True)
        ]
        residual = [v - u for v, u in zip(pred, obs["observed"], strict=True)]
        chi2 = squared_residual(residual, total)
        return Score(
            pred,
            chi2 <= LIMIT,
            {
                "chi2": chi2,
                "fixed_inputs_chi2": squared_residual(residual, cov),
                "chi2_limit": LIMIT,
                "bands": len(pred),
            },
        )

    result = paired_report(
        case,
        source,
        "Ten signed band readings with their full covariance and propagated external inputs. The 95% upper chi-squared threshold is 18.307.",
        "Constant electron mass and cold dark matter at matched high-rate distance and primordial inputs",
        unit,
        observations,
        *(score(name) for name in MODELS),
        family="Linear cosmological perturbations",
    )
    result["alternative_scores"] = {
        k: v[detector + "_score"]["chi2"]
        for k, v in data["models"].items()
        if k not in MODELS
    }
    return result


def galaxies():
    return compare("desi")


def lensing():
    return compare("act")


if __name__ == "__main__":
    writer = None
    for report in (galaxies(), lensing()):
        for point in report["comparison"]["points"]:
            row = {
                "case": report["case"],
                "unit": report["comparison"]["unit"],
                **point,
            }
            if writer is None:
                writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
