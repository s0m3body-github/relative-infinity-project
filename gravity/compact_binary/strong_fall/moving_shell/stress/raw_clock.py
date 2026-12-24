"""Recompute optical phases from ESO timestamps in two possible barycentric time conventions."""

import argparse
import json
from pathlib import Path

from simulator.comparison import rows
from . import optical

PERIOD = 0.102424062722
ASCENDING = 56000.084771047


def reductions(out):
    from astropy import units as u
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    from astropy.utils import iers
    import numpy as np

    iers.conf.auto_download = False
    frames = [r for r in rows(out / "raw-frames.csv") if r["detector"] == "Norma III"]
    spectra = rows(optical.HERE / "velocities.csv")
    if [r["exposure_id"] for r in frames] != [r["id"] for r in spectra]:
        raise ValueError("Both logs must cover the same exposures in order")
    utc = Time(
        [
            float(r["mjd_start_utc"]) + float(r["duration_s"]) / 2 / 86400
            for r in frames
        ],
        format="mjd",
        scale="utc",
        location=EarthLocation.from_geodetic(
            -70.404 * u.deg, -24.627 * u.deg, 2635 * u.m
        ),
    )
    bary = utc.tdb + utc.light_travel_time(SkyCoord(57.1818 * u.deg, 4.5366 * u.deg))
    printed = np.array([float(r["mjd"]) for r in spectra])
    phases = np.array([float(r["phase"]) for r in spectra])
    result = {}
    for key, mjd in (
        ("printed_MJD", printed),
        ("raw_TDB", bary.tdb.mjd),
        ("raw_TCB", bary.tcb.mjd),
    ):
        cycle = (mjd - ASCENDING) / PERIOD
        difference = ((cycle - phases + 0.5) % 1 - 0.5) * PERIOD * 86400
        shift = (printed - mjd) * 86400
        fit = optical.velocities(
            phases={
                int(r["id"]): float(c % 1) for r, c in zip(spectra, cycle, strict=True)
            }
        )
        result[key] = {
            "printed_minus_reconstructed_mid_s": [float(min(shift)), float(max(shift))],
            "phase_minus_printed_s": [float(min(difference)), float(max(difference))],
            "selected_velocity_fit": fit,
        }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/directional-stress"))
    out = parser.parse_args().out
    (out / "raw-clock.json").write_text(json.dumps(reductions(out), indent=2) + "\n")
