"""Propagate the fifteen shared early-fit errors and reused station anchors into both sites."""

import argparse
import json
from contextlib import closing
from pathlib import Path

import numpy as np
from astropy.utils import iers
from jplephem.pck import PCK
from jplephem.spk import SPK

from .. import normal_points as points
from ..interior.fit import partials, trajectory
from ..rotation import fit as rigid
from ..rotation.propagation import environment
from .forecast import station_geometry
from .records import DATA, csv_rows


def run(directory, workers):
    iers.conf.auto_download = False
    meta = json.loads((directory / "combined.json").read_text())
    par = np.array(meta["parameters"])
    spin = np.array(meta["core_seed_rad_day"])
    rows = csv_rows(directory / "observations.csv")
    blocks = []
    all_points = []
    sites = []
    dates = []
    los = []
    offsets = []
    with (
        SPK.open(str(rigid.KERNEL)) as ep,
        closing(PCK.open(str(rigid.SPIN))) as pck,
        iers.earth_orientation_table.set(iers.IERS_B.open()),
    ):
        for station in ["7045", "7845"]:
            pts = [
                points.Point(
                    r["utc"],
                    int(r["target"]),
                    0,
                    float(r["error_ps"]) if r["error_ps"] else None,
                    *[
                        float(r[k])
                        for k in ("pressure_hpa", "temperature_c", "humidity_pct")
                    ],
                )
                for r in rows
                if r["station"] == station
            ]
            g = station_geometry(ep, pck, station, pts)
            sites.append((g, pts))
            blocks.append(list(points.brackets(pts)))
            all_points.extend(pts)
        end = float(np.ceil(max(max(g.epoch) for g, _ in sites)) + 1)
        table = environment(ep, rigid.START, end + 1, 0.25)

        def path(v):
            return trajectory(
                ep, pck, "both", v, end, 0.5, 0.25, table, spin, figure=True, geodetic=1
            )

        traj = path(par)
        for g, _ in sites:
            _, d, l = g.predict(traj.position, attitude=traj.attitude)
            dates.append(d)
            los.append(l)
            offsets.append(g.reflectors)
        cols = meta["active_indices"]
        J = partials(
            path,
            par,
            np.concatenate(dates),
            np.vstack(los),
            np.vstack(offsets),
            cols,
            workers,
        )
    W = np.zeros((sum(map(len, blocks)), len(all_points)))
    i0 = j0 = 0
    for (_, pts), group in zip(sites, blocks):
        for j, (i, a, b, w) in enumerate(group):
            W[j0 + j, np.array([i, a, b]) + i0] = [1.0, w - 1.0, -w]
        j0 += len(group)
        i0 += len(pts)
    D = W @ J
    cal = D @ np.array(meta["monthly_covariance"]) @ D.T
    sigma = np.array(
        [
            np.nan if p.error_ps is None else float(p.error_ps) * points.M_PER_PS
            for p in all_points
        ]
    )
    M = W * np.nan_to_num(sigma)
    measure = M @ M.T
    U = (W[:, ~np.isfinite(sigma)] != 0).astype(int)
    measure[U @ U.T > 0] = np.nan
    np.savez_compressed(
        directory / "covariance.npz",
        W=W,
        calibration_m2=cal,
        measurement_m2=measure,
        projected_derivative_m=D,
        station=np.array(["7045"] * len(blocks[0]) + ["7845"] * len(blocks[1])),
        utc=np.array(
            [pts[i].utc for (_, pts), group in zip(sites, blocks) for i, *_ in group]
        ),
    )
    for station, idx in [
        ("7045", slice(0, len(blocks[0]))),
        ("7845", slice(len(blocks[0]), None)),
    ]:
        print(
            station,
            np.median(np.sqrt(np.diag(cal))[idx]),
            np.max(np.sqrt(np.diag(cal))[idx]),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=DATA)
    p.add_argument("--workers", type=int, default=6)
    a = p.parse_args()
    run(a.data, a.workers)
