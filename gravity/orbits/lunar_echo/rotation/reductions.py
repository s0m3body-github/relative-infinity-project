"""Match station exposures across reductions even when the representative transmit epoch moves."""

import argparse
import json
import re
from contextlib import closing
from pathlib import Path
from statistics import median

import numpy as np
from astropy.utils import iers
from jplephem.pck import PCK
from jplephem.spk import SPK

from .. import normal_points as n
from ..light_time import Geometry
from .archive import crd
from .fit import HERE, KERNEL, SPIN, WORK


def exposures(files):
    by_run = {}
    for path in files:
        for block in re.split(r"(?im)(?=^h1\s)", path.read_text(errors="replace")):
            grab = re.search(
                r"(?im)^00 run\.refl\.shots\.thresh\.yield\.net\s+(\w+\.r\d+)", block
            )
            if not grab:
                continue
            details = {}
            for point, version in crd(block.encode(), details):
                if point.utc >= "2021":
                    continue
                label = (grab[1], point.utc)
                interval = details[point.utc, point.target]
                if label not in by_run or version > by_run[label][0]:
                    by_run[label] = version, point, interval["start"], interval["end"]
    return by_run


def run(nasa, original, out):
    iers.conf.auto_download = False
    n.verify_crd(original)
    first = exposures([original])
    second = exposures(sorted(nasa.glob("*.np2")))
    same = first.keys() & second.keys()
    old_only = first.keys() - same
    new_only = second.keys() - same
    candidates = {
        k: [
            j
            for j in new_only
            if k[0] == j[0]
            and first[k][2] <= second[j][3]
            and second[j][2] <= first[k][3]
        ]
        for k in old_only
    }
    assigned = {
        k: js[0]
        for k, js in candidates.items()
        if len(js) == 1 and sum(js[0] in group for group in candidates.values()) == 1
    }
    moved = sorted(assigned)
    old = {k: first[k][1] for k in moved}
    new = {k: second[assigned[k]][1] for k in moved}
    delta = {}
    with SPK.open(str(KERNEL)) as ep, closing(PCK.open(str(SPIN))) as pck:
        for label, values in [("old", old), ("new", new)]:
            selected = [values[k] for k in moved]
            geo = Geometry(ep, pck, selected)
            deltas = (
                (
                    np.array([float(r.time_s) for r in selected])
                    - geo.predict(geo.baseline)[0]
                )
                * n.C
                / 2
            )
            delta[label] = deltas
    corrected = delta["new"] - delta["old"]
    out.write_text(
        json.dumps(
            {
                "old_exposures": len(first),
                "new_exposures": len(second),
                "matched": len(same) + len(moved),
                "old_only": sorted(old_only - assigned.keys()),
                "new_only": sorted(new_only - set(assigned.values())),
                "changed_epochs": len(moved),
                "changed_epoch_JPL_reduced_rms_m": float(
                    np.sqrt(np.mean(corrected**2))
                ),
                "changed_epoch_JPL_reduced_median_m": median(corrected),
                "changed_epoch_JPL_reduced_max_abs_m": float(max(abs(corrected))),
                "retimed": [
                    {
                        "run": k[0],
                        "old_epoch": old[k].utc,
                        "new_epoch": new[k].utc,
                        "difference_after_JPL_time_transport_m": float(x),
                    }
                    for k, x in zip(moved, corrected)
                ],
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nasa", type=Path, default=WORK / "cddis")
    p.add_argument(
        "--original", type=Path, default=Path("build/lunar-echo/APOLLO_2006_2020.crd")
    )
    p.add_argument("--out", type=Path, default=HERE / "data/reductions.json")
    a = p.parse_args()
    run(a.nasa, a.original, a.out)
