"""Generate and seal model round trips using epochs and station weather only."""

import argparse
import csv
import hashlib
import json
from contextlib import closing
from pathlib import Path

import numpy as np
from astropy.utils import iers
from jplephem.pck import PCK
from jplephem.spk import SPK

from .. import normal_points as points
from ..interior import fit as interior
from ..light_time import Geometry
from ..rotation import fit as rigid
from ..rotation.propagation import environment
from .fit import HERE, SWITCHES, WORK


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def station_geometry(ep, pck, station, points):
    if station == "7045":
        return Geometry(ep, pck, points)
    if station != "7845":
        raise ValueError(f"Unmodelled station {station}")
    return Geometry(
        ep,
        pck,
        points,
        site_xyz=np.array([4581692.096, 556196.137, 4389355.111]),
        site_velocity=np.array([-0.016, 0.019, 0.019]),
        wavelength_um=1.0642,
    )


def run(out):
    iers.conf.auto_download = False
    with (out / "epochs.csv").open() as f:
        rows = list(csv.DictReader(f))
    stations = {}
    for row in rows:
        stations.setdefault(row["station"], []).append(
            points.Point(
                row["utc"],
                int(row["target"]),
                0,
                None,
                *(
                    float(row[k])
                    for k in ("pressure_hpa", "temperature_c", "humidity_pct")
                ),
            )
        )
    fits = {
        k: (interior.HERE / "data/both.json" if k == "control" else out / (k + ".json"))
        for k in SWITCHES
    }
    predicted = {}
    with (
        SPK.open(str(rigid.KERNEL)) as ep,
        closing(PCK.open(str(rigid.SPIN))) as pck,
        iers.earth_orientation_table.set(iers.IERS_B.open()),
    ):
        geom = {}
        for station, sample in stations.items():
            geom[station] = station_geometry(ep, pck, station, sample)
        end = float(np.ceil(max(max(g.epoch) for g in geom.values())) + 1)
        for step, spacing in ((0.5, 0.25), (0.25, 0.125)):
            table = environment(ep, rigid.START, end + 1, spacing)
            for k, (figure, geodetic) in SWITCHES.items():
                if step == 0.25 and k not in ("control", "combined"):
                    continue
                label = k if step == 0.5 else k + "_fine"
                fit = json.loads(fits[k].read_text())
                par = np.array(fit["parameters"])
                path = interior.trajectory(
                    ep,
                    pck,
                    "both",
                    par,
                    end,
                    step,
                    spacing,
                    table,
                    np.array(fit["core_seed_rad_day"]),
                    figure=figure,
                    geodetic=geodetic,
                )
                if label == "combined":
                    primary = path
                predicted[label] = {
                    station: g.predict(path.position, attitude=path.attitude)[0]
                    for station, g in geom.items()
                }
                print("forecast", label, flush=True)
        for label in ("de421", "combined_jpl_attitude", "jpl_combined_attitude"):
            predicted[label] = {
                station: g.predict(
                    primary.position
                    if label == "combined_jpl_attitude"
                    else g.baseline,
                    attitude=primary.attitude
                    if label == "jpl_combined_attitude"
                    else None,
                )[0]
                for station, g in geom.items()
            }
    columns = list(predicted)
    with (out / "forecasts.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["station", "utc", "target", *columns])
        for station, obs in stations.items():
            for i, p in enumerate(obs):
                w.writerow(
                    [
                        station,
                        p.utc,
                        p.target,
                        *[f"{predicted[k][station][i]:.13f}" for k in columns],
                    ]
                )
    files = {
        "protocol": HERE / "protocol.md",
        "epochs": out / "epochs.csv",
        "archive": out / "archive.json",
        "forecasts": out / "forecasts.csv",
        **fits,
    }
    (out / "freeze.json").write_text(
        json.dumps({k: sha(p) for k, p in files.items()}, indent=2) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=WORK)
    run(p.parse_args().out)
