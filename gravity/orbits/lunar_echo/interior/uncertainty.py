"""Propagate shared errors, diagnose the remaining lunar discrepancy and check the lag approximation."""

import argparse
import csv
import json
from contextlib import closing
from pathlib import Path

import numpy as np
from astropy.utils import iers
from jplephem.pck import PCK
from jplephem.spk import SPK

from .. import normal_points as points
from ..light_time import Geometry
from ..records import stats
from ..rotation import fit as rigid
from ..rotation import torque_balance
from .fit import END, WORK, forcing, trajectory
from .physics import K2, seismic_fraction
from .records import DATA, fresh_points, read_predictions


def run(data, out):
    iers.conf.auto_download = False
    out.mkdir(exist_ok=True, parents=True)
    station = fresh_points(data)
    index = read_predictions(data)
    if any((p.utc, p.target) not in index for p in station):
        raise ValueError("Missing forecast at a station epoch")
    brackets = list(points.brackets(station))
    members = [station[i] for i, *_ in brackets]
    w = np.zeros((len(brackets), len(station)))
    for row, (i, a, b, frac) in enumerate(brackets):
        w[row, [i, a, b]] = [1.0, frac - 1.0, -frac]
    sigma = np.array(
        [
            float(p.error_ps) * points.M_PER_PS if p.error_ps is not None else np.nan
            for p in station
        ]
    )
    missing = ~np.isfinite(sigma)
    nominal = w * np.nan_to_num(sigma)
    measurement = nominal @ nominal.T
    shared_unknown = w[:, missing] != 0.0
    measurement[(shared_unknown.astype(int) @ shared_unknown.T) > 0] = np.nan
    with np.load(data / "sensitivities.npz") as linked:
        row_lookup = {
            (day, q): i
            for i, (day, q) in enumerate(zip(linked["utc"], linked["target"]))
        }
        design = linked["derivative_m"][
            [row_lookup[(p.utc, p.target)] for p in station]
        ]
        projection = w @ design
        fit_cov = projection @ linked["covariance"] @ projection.T
    np.savez_compressed(
        out / "bracket_covariance.npz",
        utc=np.array([p.utc for p in members]),
        target=np.array([p.target for p in members]),
        W=w,
        calibration_m2=fit_cov,
        measurement_m2=measurement,
    )
    meta = json.loads((data / "both.json").read_text())
    par = np.array(meta["parameters"])
    with SPK.open(str(rigid.KERNEL)) as ep, closing(PCK.open(str(rigid.SPIN))) as pck:
        g = Geometry(ep, pck, station)
        path = trajectory(
            ep,
            pck,
            "both",
            par,
            END,
            0.5,
            0.25,
            forcing(ep, 0.25),
            np.array(meta["core_seed_rad_day"]),
        )
        coupled_orbit = g.predict(path.position)[0] + 2 * par[12] / points.C
        coupled_attitude = g.predict(g.baseline, attitude=path.attitude)[0]
        with (out / "hybrid_times.csv").open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(
                [
                    "utc",
                    "target",
                    "coupled_orbit_jpl_orientation_s",
                    "jpl_orbit_coupled_orientation_s",
                ]
            )
            writer.writerows(
                (p.utc, p.target, f"{a:.13f}", f"{b:.13f}")
                for p, a, b in zip(station, coupled_orbit, coupled_attitude)
            )
        days = np.arange(rigid.START + 1.5, 6939.0, 3.0)

        def tensor(t):
            return (
                torque_balance.body_state(ep, pck, t)[3]
                * K2
                / torque_balance.COEFF["K2M"]
            )

        eq = tensor(days)
        ds = 0.005
        fitlag = par[13]
        retarded = tensor(days - fitlag)
        approximation = eq - fitlag * (tensor(days + ds) - tensor(days - ds)) / (2 * ds)
        lag_error = np.linalg.norm(approximation - retarded, axis=(1, 2))
        lag_effect = np.linalg.norm(eq - retarded, axis=(1, 2))

        def hybrid(times):
            d = (times - np.array([float(p.time_s) for p in station])) * points.C / 2
            return stats(members, (w @ d).tolist())

    known = np.isfinite(np.diag(measurement))
    subset = measurement[np.ix_(known, known)]
    d = np.sqrt(np.diag(subset))
    corr = subset / np.outer(d, d) - np.eye(len(d))
    result = {
        "calibration_median_sigma_m": float(np.median(np.sqrt(np.diag(fit_cov)))),
        "known_measurement_median_sigma_m": float(np.median(d)),
        "known_count": int(sum(known)),
        "largest_known_offdiagonal_correlation": float(np.max(np.abs(corr))),
        "jpl_orbit_coupled_attitude": hybrid(coupled_attitude),
        "coupled_orbit_jpl_attitude": hybrid(coupled_orbit),
        "lag_truncation_rms_over_lag_effect_rms": float(
            np.linalg.norm(lag_error) / np.linalg.norm(lag_effect)
        ),
        "seismic_shell_fraction": seismic_fraction(),
        "seismic_radius_box_fraction": [
            seismic_fraction(310, 250),
            seismic_fraction(350, 230),
        ],
    }
    (out / "uncertainty.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=DATA)
    p.add_argument("--out", type=Path, default=WORK)
    a = p.parse_args()
    run(a.data, a.out)
