"""Evaluate the rigid Euler equation on JPL's pre-2019 orbit and mantle motion."""

import argparse
import json
from contextlib import closing
from pathlib import Path

import numpy as np
from jplephem.pck import PCK
from jplephem.spk import SPK
from scipy.spatial.transform import Rotation

from gravity.orbits.mercury.ranges import DAY, epv

from ..light_time import MU
from .fit import HERE, KERNEL, SPIN, START
from .physics import material, shape_effect
from .propagation import COEFF, MOON_RADIUS


def inertia_tide(axis, strength):
    """Trace-free equilibrium deformation divided by MR² in the lunar body frame."""
    return -np.asarray(strength)[..., None, None] * (
        axis[..., None] * axis[..., None, :] - np.eye(3) / 3
    )


def body_state(ep, pck, days):
    ang, rate = pck.segments[0].compute(2451545.0, days, True)
    _, theta, psi = ang
    p, t, s = rate * DAY
    omega = np.column_stack(
        (
            p * np.sin(theta) * np.sin(psi) + t * np.cos(psi),
            p * np.sin(theta) * np.cos(psi) - t * np.sin(psi),
            p * np.cos(theta) + s,
        )
    )
    rotate = Rotation.from_euler("ZXZ", ang.T).inv()
    moon = epv(ep, 301, 2451545.0, days)
    vec = [rotate.apply((epv(ep, b, 2451545.0, days) - moon).T) for b in (399, 10)]
    distances = [np.linalg.norm(r, axis=1) for r in vec]
    axes = [r / d[:, None] for r, d in zip(vec, distances)]
    tide = sum(
        inertia_tide(n, COEFF["K2M"] * MU[b] / MU[301] * (MOON_RADIUS / d) ** 3)
        for b, n, d in zip((399, 10), axes, distances)
    )
    return omega, axes, distances, tide


def evaluate(ep, pck, days, step):
    omega, axes, distances, tide = body_state(ep, pck, days)
    low = body_state(ep, pck, days - step)
    high = body_state(ep, pck, days + step)
    angular = (high[0] - low[0]) / (2 * step)
    tide_rate = (high[3] - low[3]) / (2 * step)
    moments, cc, ss = material()
    torque = np.zeros_like(omega)
    deformed = np.zeros_like(omega)
    for b, n, d in zip((399, 10), axes, distances):
        torque += (
            DAY**2
            * MU[b]
            * np.array(
                [shape_effect(v, r, MOON_RADIUS, cc, ss)[1] for v, r in zip(n, d)]
            )
        )
        deformed += (
            3
            * MU[b]
            * DAY**2
            / d[:, None] ** 3
            * np.cross(n, (tide @ n[:, :, None])[:, :, 0])
        )
    rigid = moments * angular + np.cross(omega, moments * omega) - torque
    elastic = (
        rigid
        + (tide @ angular[:, :, None] + tide_rate @ omega[:, :, None])[:, :, 0]
        + np.cross(omega, (tide @ omega[:, :, None])[:, :, 0])
        - deformed
    )
    factor = 180 / np.pi * 3600 * 1000 / moments
    return rigid * factor, elastic * factor


def run(out):
    # Middle of day, every three days, away from endpoints of the fitted interval.
    days = np.arange(START + 1.5, 6939.0, 3.0)
    with SPK.open(str(KERNEL)) as ep, closing(PCK.open(str(SPIN))) as pck:
        coarse = evaluate(ep, pck, days, 0.01)
        fine = evaluate(ep, pck, days, 0.005)
    rms = lambda a: np.sqrt(np.mean(a * a, axis=0)).tolist()
    result = {
        "first_day": float(days[0]),
        "last_day": float(days[-1]),
        "epochs": len(days),
        "unit": "mas/day^2, normalized by permanent principal moments",
        "rigid_xyz_rms": rms(fine[0]),
        "equilibrium_tide_xyz_rms": rms(fine[1]),
        "derivative_halving_xyz_rms": rms(coarse[1] - fine[1]),
    }
    out.write_text(json.dumps(result, indent=2) + "\n")
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "data/torque_balance.json")
    out = parser.parse_args().out
    out.parent.mkdir(parents=True, exist_ok=True)
    run(out)
