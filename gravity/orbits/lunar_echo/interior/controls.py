"""Generate separately calibrated material controls at the same observing epochs."""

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
from ..light_time import Geometry
from ..rotation import archive
from ..rotation import fit as rigid
from .fit import END, WORK, forcing, trajectory
from .forecast import epochs
from .physics import CORE_FRACTION


def run(folder, out, epoch_file):
    iers.conf.auto_download = False
    fresh = epochs(epoch_file)
    stations = (
        [p for p in points.read() if p.utc >= points.SPLIT]
        + archive.observations()
        + fresh
    )
    with SPK.open(str(rigid.KERNEL)) as ep, closing(PCK.open(str(rigid.SPIN))) as pck:
        g = Geometry(ep, pck, stations)
        tables = {s: forcing(ep, s) for s in (0.125, 0.25)}
        names = ("pressure-only", "instant-tide", "seismic-shell", "refined")
        fits = {
            name: (
                folder / (name + ".json")
                if name != "refined"
                else folder / "refined/both.json"
            )
            for name in names
        }

        def one(name):
            fit = json.loads(fits[name].read_text())
            par = np.array(fit["parameters"])
            s = fit["spacing"]
            orbit = trajectory(
                ep,
                pck,
                "both",
                par,
                END,
                fit["step"],
                s,
                tables[s],
                np.array(fit["core_seed_rad_day"]),
                fraction=fit.get("core_fraction", CORE_FRACTION),
            )
            return (
                g.predict(orbit.position, attitude=orbit.attitude)[0]
                + 2 * par[12] / points.C
            )

        # The JPL readers share a file handle. Evaluate each light-time calculation in sequence.
        curves = [one(name) for name in names]
    with (out / "controls.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["utc", "target", *names])
        for i, p in enumerate(stations):
            w.writerow([p.utc, p.target, *[f"{a[i]:.13f}" for a in curves]])
    hashes = {k: hashlib.sha256(v.read_bytes()).hexdigest() for k, v in fits.items()}
    hashes["controls.csv"] = hashlib.sha256(
        (out / "controls.csv").read_bytes()
    ).hexdigest()
    (out / "control_freeze.json").write_text(json.dumps(hashes, indent=2) + "\n")
    print(hashes, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--calibrations", type=Path, default=WORK)
    p.add_argument("--epochs", type=Path, default=WORK / "epochs.csv")
    p.add_argument("--out", type=Path, default=WORK)
    a = p.parse_args()
    run(a.calibrations, a.out, a.epochs)
