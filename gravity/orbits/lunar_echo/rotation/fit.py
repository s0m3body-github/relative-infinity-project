"""Fit the initial orbit, orientation, spin and range zero on pre-2019 transmissions."""

import argparse
import hashlib
import json
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path

import numpy as np
from astropy.utils import iers
from jplephem.pck import PCK
from jplephem.spk import SPK
from scipy.spatial.transform import Rotation

from gravity.orbits.mercury.orbit import field_ppn

from .. import normal_points as points
from ..fit import fit_step
from ..light_time import Geometry
from .physics import rotation_seed
from .propagation import Path as Orbit
from .propagation import environment

START, END = 2286.0, 8787.0
HERE = Path(__file__).parent
KERNEL = Path("build/mercury/de421.bsp")
SPIN = Path("build/lunar-echo/moon_pa_de421_1900-2050.bpc")
WORK = Path("build/lunar-rotation")
PERTURB = np.array([0.008] * 3 + [0.0006] * 3 + [2e-6] * 3 + [4e-7] * 3)


def initial(ep, pck, correction):
    xyz = np.subtract(
        ep[3, 301].compute_and_differentiate(2451545.0, START),
        ep[3, 399].compute_and_differentiate(2451545.0, START),
    ).ravel()
    q, omega = rotation_seed(pck, START)
    rotation = Rotation.from_quat(q) * Rotation.from_rotvec(correction[6:9])
    return np.r_[xyz + correction[:6], rotation.as_quat(), omega + correction[9:12]]


def partials(make, params, dates, los, offsets, workers):
    def one(j):
        delta = np.zeros(13)
        delta[j] = PERTURB[j]

        def endpoints(v):
            path = make(v)
            return path.position(dates) + path.attitude(dates).apply(offsets)

        diff = endpoints(params + delta) - endpoints(params - delta)
        return 1000 * np.sum(los * diff, axis=1) / (2 * PERTURB[j])

    with ThreadPoolExecutor(workers) as pool:
        return np.column_stack([*pool.map(one, range(12)), np.ones(len(dates))])


def covariance(design, errors, nights):
    counts = Counter(nights)
    w = np.array([1 / counts[n] for n in nights])
    scale = np.linalg.norm(np.sqrt(w)[:, None] * design, axis=0)
    d = design / scale
    bread = np.linalg.inv(d.T @ (w[:, None] * d))
    months = np.array([n[:7] for n in nights])
    clusters = np.array(
        [
            np.sum(d[months == m] * (w * errors)[months == m, None], axis=0)
            for m in sorted(set(months))
        ]
    )
    cov = bread @ (clusters.T @ clusters) @ bread
    return cov / np.outer(scale, scale) * len(clusters) / (len(clusters) - 1)


def cache_environment(ep, spacing):
    WORK.mkdir(parents=True, exist_ok=True)
    save = WORK / f"env-{spacing}.npy"
    if not save.exists():
        np.save(save, environment(ep, START, END, spacing))
    return np.load(save, mmap_mode="r")


def run(step, spacing, workers, out):
    if field_ppn() != (1, 1):
        raise ValueError(
            "The rotational forecast requires a new 1PN comparison for changed field parameters"
        )
    iers.conf.auto_download = False
    early = [p for p in points.read() if p.utc < points.SPLIT]
    nights = [p.utc[:10] for p in early]
    obs = np.array([float(p.time_s) for p in early])
    with SPK.open(str(KERNEL)) as ep, closing(PCK.open(str(SPIN))) as pck:
        g = Geometry(ep, pck, early)
        table = cache_environment(ep, spacing)
        last = float(np.ceil(max(g.epoch)) + 1)

        def make(params):
            return Orbit(initial(ep, pck, params), START, last, step, spacing, table)

        params = np.zeros(13)
        history = []
        for i in range(7):
            path = make(params)
            times, dates, los = g.predict(path.position, attitude=path.attitude)
            residual = (times - obs) * points.C / 2 + params[-1]
            if i in (0, 2):
                design = partials(make, params, dates, los, g.reflectors, workers)
            delta, cond = fit_step(design, residual, nights)
            effect = max(abs(design @ delta))
            history.append(
                {
                    "iteration": i,
                    "rms_m": float(np.sqrt(np.mean(residual**2))),
                    "correction_m": float(effect),
                    "condition": cond,
                }
            )
            print(history[-1], flush=True)
            if effect < 0.015 or i == 6:
                break
            params += delta
        out.parent.mkdir(parents=True, exist_ok=True)
        meta = {
            "start_day": START,
            "end_day": END,
            "step": step,
            "spacing": spacing,
            "parameters": params.tolist(),
            "order": "delta xyz km, delta velocity km/day, body right rotation vector rad, body spin offset rad/day, range bias m",
            "monthly_covariance": covariance(design, residual, nights).tolist(),
            "training_points": len(early),
            "training_nights": len(set(nights)),
            "last_training": early[-1].utc,
            "history": history,
            "settled": bool(effect < 0.015),
        }
        out.write_text(json.dumps(meta, indent=2) + "\n")
        print(
            "calibration sha256",
            hashlib.sha256(out.read_bytes()).hexdigest(),
            flush=True,
        )
        if not meta["settled"]:
            raise ArithmeticError(
                "Initial-state fit still has a correction above 15 mm"
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", type=float, default=0.5)
    parser.add_argument("--spacing", type=float, default=0.25)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--out", type=Path, default=WORK / "fit.json")
    args = parser.parse_args()
    run(args.step, args.spacing, args.workers, args.out)
