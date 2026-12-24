"""Re-integrate the held-out clock forecast at exactly the archived state and bias."""

import argparse
import json
from pathlib import Path

import numpy as np
from astropy.utils import iers
from jplephem.pck import PCK
from jplephem.spk import SPK

from . import normal_points as obs
from . import records
from .dynamics import Forcing
from .light_time import Geometry


def compare(kernel, orientation, step, spacing, direct=False):
    iers.conf.auto_download = False
    meta = json.loads((obs.HERE / "data/calibrations.json").read_text())["degree4_s"]
    ep, pck = SPK.open(kernel), PCK.open(orientation)
    force = Forcing(
        ep, pck, meta["start_J2000_TDB_day"], meta["end_J2000_TDB_day"], spacing, "both"
    )
    if not direct:
        force.prepare_reference(1.0, meta["torque"])
    solution = force.integrate(
        np.array(meta["initial_km_km_per_day"]), 1.0, step, meta["torque"]
    )
    all_points = obs.read()
    rows = records.read_times(all_points)
    held = [(p, r) for p, r in zip(all_points, rows, strict=True) if p.utc >= obs.SPLIT]
    g = Geometry(ep, pck, [p for p, _ in held])
    times = g.predict(lambda t: solution(t)[:3].T)[0] + 2 * meta["range_bias_m"] / obs.C
    baseline = np.array([float(r["degree4_s"]) for _, r in held])
    errors = (times - baseline) * obs.C / 2
    measured = np.array([float(p.time_s) for p, _ in held])
    ep.close()
    pck.close()
    return {
        "step_days": step,
        "forcing_spacing_days": spacing,
        "same_initial_state": True,
        "method": "direct" if direct else "fixed deviation",
        "difference_from_direct_RMS_m": float(np.sqrt(np.mean(errors**2))),
        "difference_from_direct_max_m": float(max(abs(errors))),
        "late_observed_RMS_m": float(
            np.sqrt(np.mean(((times - measured) * obs.C / 2) ** 2))
        ),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kernel", type=Path, required=True)
    p.add_argument("--orientation", type=Path, required=True)
    p.add_argument("--step", type=float, required=True)
    p.add_argument("--spacing", type=float, required=True)
    p.add_argument("--direct", action="store_true")
    a = p.parse_args()
    print(
        json.dumps(
            compare(a.kernel, a.orientation, a.step, a.spacing, a.direct), indent=2
        )
    )
