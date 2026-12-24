"""Form two-leg clock forecasts from the frozen calibration, and diagnose reflector coordinates."""

import argparse
import csv
import json
from contextlib import closing
from pathlib import Path

import numpy as np
from astropy.utils import iers
from jplephem.pck import PCK
from jplephem.spk import SPK
from scipy.spatial.transform import Rotation

from .. import normal_points as n
from ..light_time import Geometry
from . import archive
from .fit import (
    END,
    HERE,
    KERNEL,
    SPIN,
    START,
    cache_environment,
    fit_step,
    initial,
    partials,
)
from .propagation import Path as Orbit


def run(out, calibration, refined, observations, workers):
    iers.conf.auto_download = False
    out.mkdir(parents=True, exist_ok=True)
    records = n.read() + archive.observations(observations)
    meta = json.loads(calibration.read_text())
    fine = json.loads(refined.read_text())
    params = np.array(meta["parameters"])
    with SPK.open(str(KERNEL)) as ep, closing(PCK.open(str(SPIN))) as pck:
        g = Geometry(ep, pck, records)
        table = cache_environment(ep, meta["spacing"])

        def make(v):
            return Orbit(
                initial(ep, pck, v), START, END, meta["step"], meta["spacing"], table
            )

        rigid = make(params)
        rigid_s, dates, los = g.predict(rigid.position, attitude=rigid.attitude)
        historical, hdates, hlos = g.predict(g.baseline)

        def hrotation(days):
            return Rotation.from_euler(
                "ZXZ", pck.segments[0].compute(2451545.0, days, False).T
            )

        body_los = hrotation(hdates).inv().apply(hlos)
        # Switch only the orientation used to locate the reflector, holding each orbit fixed.
        rigid_on_jpl, _, _ = g.predict(g.baseline, attitude=rigid.attitude)
        jpl_on_rigid, _, _ = g.predict(rigid.position)
        rigid_s += 2 * params[-1] / n.C
        jpl_on_rigid += 2 * params[-1] / n.C
        fine_table = cache_environment(ep, fine["spacing"])

        def refined_s(p):
            x = Orbit(
                initial(ep, pck, p),
                START,
                END,
                fine["step"],
                fine["spacing"],
                fine_table,
            )
            return g.predict(x.position, attitude=x.attitude)[0] + 2 * p[-1] / n.C

        same = refined_s(params)
        refit = refined_s(np.array(fine["parameters"]))
        design = partials(make, params, dates, los, g.reflectors, workers)
        covariance = np.array(meta["monthly_covariance"])

        def se(d):
            return np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", d, covariance, d), 0))

        absolute = se(design)
        bracket = np.full(len(records), np.nan)
        for i, a, b, w in n.brackets(records):
            bracket[i] = se((design[i] - (1 - w) * design[a] - w * design[b])[None, :])[
                0
            ]
        np.savez_compressed(
            out / "sensitivities.npz",
            utc=np.array([p.utc for p in records]),
            target=np.array([p.target for p in records]),
            derivative_m=design,
            monthly_covariance=covariance,
        )
        obs = np.array([float(r.time_s) for r in records])
        all_brackets = list(n.brackets(records))
        historical_error = (historical - obs) * n.C / 2
        coord = {}
        corrected = historical.copy()
        for target in (0, 1, 2, 4):
            training = [
                (i, a, b, w)
                for i, a, b, w in all_brackets
                if records[i].target == target and records[i].utc < n.SPLIT
            ]
            ids = [i for i, *_ in training]
            err = np.array(
                [
                    historical_error[i]
                    - (1 - w) * historical_error[a]
                    - w * historical_error[b]
                    for i, a, b, w in training
                ]
            )
            change, cond = fit_step(
                body_los[ids, :], err, [records[i].utc[:10] for i in ids]
            )
            mask = np.array([r.target == target for r in records])
            corrected[mask] += 2 * (body_los[mask] @ change) / n.C
            coord[target] = {"n": len(ids), "xyz_m": change.tolist(), "condition": cond}
        (out / "coordinate_control.json").write_text(json.dumps(coord, indent=2) + "\n")
        with (out / "forecasts.csv").open("w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(
                [
                    "utc",
                    "target",
                    "rigid_s",
                    "de421_s",
                    "rigid_rotation_on_de421_s",
                    "de421_rotation_on_rigid_s",
                    "refined_same_state_s",
                    "refined_refit_s",
                    "de421_coordinate_control_s",
                    "fit_se_m",
                    "bracket_fit_se_m",
                ]
            )
            for i, r in enumerate(records):
                w.writerow(
                    [
                        r.utc,
                        r.target,
                        *[
                            f"{v[i]:.13f}"
                            for v in (
                                rigid_s,
                                historical,
                                rigid_on_jpl,
                                jpl_on_rigid,
                                same,
                                refit,
                                corrected,
                            )
                        ],
                        f"{absolute[i]:.6g}",
                        f"{bracket[i]:.6g}" if np.isfinite(bracket[i]) else "",
                    ]
                )
        relative = (
            (hrotation(dates).inv() * rigid.attitude(dates)).as_rotvec()
            * 180
            / np.pi
            * 3600
        )
        for period, mask in [
            ("diagnostic", [n.SPLIT <= r.utc < "2021" for r in records]),
            ("new", [r.utc >= "2021" for r in records]),
        ]:
            print(
                period,
                "angle rms xyz arcsec",
                np.sqrt(np.mean(relative[mask] ** 2, axis=0)),
                "unit norm drift",
                rigid.norm_drift,
                flush=True,
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "data")
    parser.add_argument(
        "--refined", type=Path, default=HERE / "data/refined_calibration.json"
    )
    parser.add_argument(
        "--calibration", type=Path, default=HERE / "data/calibration.json"
    )
    parser.add_argument(
        "--observations", type=Path, default=HERE / "data/observations.csv"
    )
    parser.add_argument("--workers", type=int, default=5)
    a = parser.parse_args()
    run(a.out, a.calibration, a.refined, a.observations, a.workers)
