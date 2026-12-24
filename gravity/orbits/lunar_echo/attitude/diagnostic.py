"""Revisit the already scored 2025 Apache data with the frozen 2026 dynamical models."""

import argparse
import csv
import json
from contextlib import closing
from pathlib import Path

import numpy as np
from astropy.utils import iers
from jplephem.pck import PCK
from jplephem.spk import SPK

from .. import normal_points as n
from ..interior import fit as interior
from ..interior.records import fresh_points
from ..records import stats
from ..rotation import fit as rigid
from .fit import SWITCHES
from .forecast import station_geometry
from .records import DATA


def run(out):
    pts = fresh_points(interior.HERE / "data")
    groups = list(n.brackets(pts))
    options = ["control", "figure", "precession", "combined", "de421"]
    values = {}
    iers.conf.auto_download = False
    with (
        SPK.open(str(rigid.KERNEL)) as ep,
        closing(PCK.open(str(rigid.SPIN))) as pck,
        iers.earth_orientation_table.set(iers.IERS_B.open()),
    ):
        g = station_geometry(ep, pck, "7045", pts)
        end = float(np.ceil(max(g.epoch)) + 1)
        table = interior.forcing(ep, 0.25)
        for k in options:
            if k == "de421":
                pred = g.predict(g.baseline)[0]
            else:
                meta = json.loads(
                    (
                        (interior.HERE / "data/both.json")
                        if k == "control"
                        else (DATA / (k + ".json"))
                    ).read_text()
                )
                figure, geo = SWITCHES[k]
                traj = interior.trajectory(
                    ep,
                    pck,
                    "both",
                    np.array(meta["parameters"]),
                    end,
                    0.5,
                    0.25,
                    table,
                    np.array(meta["core_seed_rad_day"]),
                    figure=figure,
                    geodetic=geo,
                )
                pred = g.predict(traj.position, attitude=traj.attitude)[0]
            e = (pred - np.array([float(p.time_s) for p in pts])) * n.C / 2
            values[k] = [
                float(e[i] - (1 - w) * e[a] - w * e[b]) for i, a, b, w in groups
            ]
            print(
                k, stats([pts[i] for i, *_ in groups], values[k])["equal_night_rms_m"]
            )
    with out.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["utc", "target", *[k + "_minus_observed_m" for k in options]])
        writer.writerows(
            [pts[i].utc, pts[i].target, *[values[k][j] for k in options]]
            for j, (i, *_) in enumerate(groups)
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=DATA / "diagnostic_2025.csv")
    run(p.parse_args().out)
