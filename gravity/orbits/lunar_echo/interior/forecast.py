"""Generate times at transmit epochs and freeze predictions before scoring the 2025 ranges."""

import argparse
import csv
import hashlib
import json
from contextlib import closing
from fractions import Fraction
from pathlib import Path

import numpy as np
from astropy.utils import iers
from jplephem.pck import PCK
from jplephem.spk import SPK

from .. import normal_points as points
from ..light_time import Geometry
from ..rotation import archive
from ..rotation import fit as rigid
from .fit import END, HERE, VARIANTS, WORK, forcing, partials, trajectory
from .physics import K2


def epochs(path):
    with path.open() as f:
        return [
            points.Point(
                r["utc"],
                int(r["target"]),
                Fraction(0),
                None,
                float(r["pressure_hpa"]),
                float(r["temperature_c"]),
                int(r["humidity_pct"]),
            )
            for r in csv.DictReader(f)
        ]


def run(early, dates_file, out, workers):
    iers.conf.auto_download = False
    date_only = epochs(dates_file)
    diagnostic = [
        p for p in points.read() if p.utc >= points.SPLIT
    ] + archive.observations()
    stations = diagnostic + date_only
    out.mkdir(exist_ok=True, parents=True)
    metadata = {}
    predicted = {}
    with SPK.open(str(rigid.KERNEL)) as ep, closing(PCK.open(str(rigid.SPIN))) as pck:
        g = Geometry(ep, pck, stations)
        predicted["de421"] = g.predict(g.baseline)[0]
        tables = {s: forcing(ep, s) for s in (0.125, 0.25)}
        raw_fits = {
            v: (
                rigid.HERE / "data/calibration.json"
                if v == "rigid"
                else early / (v + ".json")
            )
            for v in VARIANTS
        }
        joint = json.loads(raw_fits["both"].read_text())
        spin = np.array(joint["core_seed_rad_day"])
        for variant in VARIANTS:
            fit = json.loads(raw_fits[variant].read_text())
            params = np.array(
                fit["parameters"] + ([0.0, 0.0] if variant == "rigid" else [])
            )

            def path(v, step=0.5, spacing=0.25, k2=K2, model=variant):
                return trajectory(
                    ep, pck, model, v, END, step, spacing, tables[spacing], spin, k2
                )

            base = path(params)
            times, dates, los = g.predict(base.position, attitude=base.attitude)
            predicted[variant] = times + 2 * params[12] / points.C
            finer = path(params, 0.25, 0.125)
            predicted[variant + "_refined"] = (
                g.predict(finer.position, attitude=finer.attitude)[0]
                + 2 * params[12] / points.C
            )
            metadata[variant] = {
                "calibration_sha256": hashlib.sha256(
                    raw_fits[variant].read_bytes()
                ).hexdigest(),
                "quaternion_max_norm_drift": base.norm_drift,
            }
            if variant == "both":
                # Hold the state fixed for the GRAIL one-standard-error perturbation.
                varied = path(params, k2=K2 + 0.00018)
                predicted["both_grail_plus_se"] = (
                    g.predict(varied.position, attitude=varied.attitude)[0]
                    + 2 * params[12] / points.C
                )
                active = fit["active_indices"]

                design = partials(
                    path, params, dates, los, g.reflectors, active, workers
                )
                np.savez_compressed(
                    out / "sensitivities.npz",
                    utc=np.array([p.utc for p in stations]),
                    target=np.array([p.target for p in stations]),
                    derivative_m=design,
                    indices=active,
                    covariance=np.array(fit["monthly_covariance"]),
                )
            print("forecast", variant, flush=True)
    with (out / "forecasts.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["utc", "target", *predicted])
        for i, p in enumerate(stations):
            w.writerow([p.utc, p.target, *[f"{a[i]:.13f}" for a in predicted.values()]])
    metadata["forecasts_sha256"] = hashlib.sha256(
        (out / "forecasts.csv").read_bytes()
    ).hexdigest()
    metadata["epoch_metadata_sha256"] = hashlib.sha256(
        dates_file.read_bytes()
    ).hexdigest()
    (out / "freeze.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print("sealed", metadata["forecasts_sha256"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--calibrations", type=Path, default=HERE / "data")
    p.add_argument("--epochs", type=Path, default=WORK / "epochs.csv")
    p.add_argument("--out", type=Path, default=WORK)
    p.add_argument("--workers", type=int, default=10)
    a = p.parse_args()
    run(a.calibrations, a.epochs, a.out, a.workers)
