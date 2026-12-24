"""Reproduce the combined lunar clock prediction on the historical rotation sample."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter()

import csv
from contextlib import closing
from dataclasses import replace
import json
from pathlib import Path
import numpy as np
from astropy.utils import iers
from jplephem.pck import PCK
from jplephem.spk import SPK

from ..rotation import records
from .forecast import (
    station_geometry,
    environment,
    SWITCHES,
    interior,
    HERE,
    points,
    rigid,
    sha,
)


def run(out):
    sample = [
        replace(p, time_s=0, error_ps=None)
        for p, _ in records.inputs()
        if p.utc >= "2021"
    ]
    data = HERE / "data"
    fit = data / "combined.json"
    if sha(fit) != json.loads((data / "freeze.json").read_text())["combined"]:
        raise ValueError("Changed calibration")
    meta = json.loads(fit.read_text())
    par = np.array(meta["parameters"])
    figure, geodetic = SWITCHES["combined"]
    predictions = []
    iers.conf.auto_download = False
    with (
        SPK.open(str(rigid.KERNEL)) as ep,
        closing(PCK.open(str(rigid.SPIN))) as pck,
        iers.earth_orientation_table.set(iers.IERS_B.open()),
    ):
        g = station_geometry(ep, pck, "7045", sample)
        end = float(np.ceil(max(g.epoch)) + 1)
        for step, spacing in ((0.5, 0.25), (0.25, 0.125)):
            table = environment(ep, rigid.START, end + 1, spacing)
            path = interior.trajectory(
                ep,
                pck,
                "both",
                par,
                end,
                step,
                spacing,
                table,
                np.array(meta["core_seed_rad_day"]),
                figure=figure,
                geodetic=geodetic,
            )
            times = (
                g.predict(path.position, attitude=path.attitude)[0]
                + 2 * par[12] / points.C
            )
            predictions.append([f"{t:.13f}" for t in times])
    out.parent.mkdir(exist_ok=True, parents=True)
    with out.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["utc", "target", "nominal_s", "fine_s"])
        writer.writerows(
            (p.utc, p.target, a, b)
            for p, a, b in zip(sample, *predictions, strict=True)
        )


if __name__ == "__main__":
    run(Path("build/interval-audit/rotation.csv"))
