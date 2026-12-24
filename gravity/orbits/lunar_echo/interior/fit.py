"""Fit each material variant on pre-2019 echoes, with an independent historical core seed."""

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
from numba import njit
from scipy.optimize import lsq_linear
from scipy.spatial.transform import Rotation

from gravity.orbits.mercury.orbit import field_ppn
from gravity.orbits.mercury.ranges import DAY

from .. import normal_points as points
from ..light_time import Geometry
from ..rotation import fit as rigid
from ..rotation.propagation import COEFF, environment
from .physics import (
    CORE_FRACTION,
    FLATTENING,
    core_exchange,
    material,
    seismic_fraction,
)
from .physics import (
    Path as InteriorPath,
)

HERE = Path(__file__).parent
WORK = Path("build/lunar-interior")
VARIANTS = ("rigid", "mantle", "core", "both")
END = 9500.0  # after 2025 and before the end of the ephemeris
LAG_MAX = 0.5
DRAG_MAX = 10.0
PERTURB = np.r_[rigid.PERTURB, 0.0, 0.02, 0.25]


@njit(cache=True)
def driven_core(rotations, omega, core, friction, initial, step):
    h = rotations[0] @ (core * initial)
    for i in range(0, len(omega) - 2, 2):
        k = np.empty((4, 3))
        for j, offset in enumerate((0, 1, 1, 2)):
            stage = h if j == 0 else h + step * (0.5 if j < 3 else 1.0) * k[j - 1]
            rot = rotations[i + offset]
            spin = (rot.T @ stage) / core
            transfer, _ = core_exchange(omega[i + offset], spin, core, friction)
            k[j] = -(rot @ transfer)
        h += step / 6 * (k[0] + 2 * k[1] + 2 * k[2] + k[3])
    return rotations[-1].T @ h / core


def core_seed(pck, step=1.0, fraction=CORE_FRACTION):
    origin = COEFF["JDEPOC"] - 2451545.0
    count = int(np.ceil((rigid.START - origin) / step))
    step = (rigid.START - origin) / count
    days = np.linspace(origin, rigid.START, 2 * count + 1)
    angles, rates = pck.segments[0].compute(2451545.0, days, True)
    p, t, s = rates * DAY
    _, theta, psi = angles
    omega = np.column_stack(
        (
            p * np.sin(theta) * np.sin(psi) + t * np.cos(psi),
            p * np.sin(theta) * np.cos(psi) - t * np.sin(psi),
            p * np.cos(theta) + s,
        )
    )
    rot = Rotation.from_euler("ZXZ", angles.T).as_matrix()
    polar = material()[0][2]
    core = polar * fraction * np.array([1 - FLATTENING, 1 - FLATTENING, 1.0])
    spin = np.array([COEFF["OMGC" + a] for a in "XYZ"])
    return driven_core(rot, omega, core, polar * COEFF["KVC"], spin, step)


def forcing(ep, spacing):
    WORK.mkdir(exist_ok=True, parents=True)
    file = WORK / f"forcing-{spacing}.npy"
    if not file.exists():
        np.save(file, environment(ep, rigid.START, END, spacing))
    return np.load(file, mmap_mode="r")


def trajectory(
    ep,
    pck,
    variant,
    par,
    end,
    step,
    spacing,
    table,
    spin,
    k2=None,
    fraction=CORE_FRACTION,
    figure=False,
    geodetic=0,
):
    base = rigid.initial(ep, pck, par)
    if variant == "rigid":
        return rigid.Orbit(base, rigid.START, end, step, spacing, table)
    lag = par[13] if variant in ("both", "mantle") else -1.0
    drag = par[14] if variant in ("both", "core") else -1.0
    return InteriorPath(
        base,
        spin,
        rigid.START,
        end,
        step,
        spacing,
        table,
        lag,
        drag,
        core_fraction=fraction,
        figure=figure,
        geodetic=geodetic,
        **({} if k2 is None else {"k2": k2}),
    )


def partials(path, par, dates, los, offsets, columns, workers):
    """Numerical range derivatives, with unilateral differences at zero dissipation."""

    def derivative(j):
        if j == 12:
            return np.ones(len(dates))
        d = np.zeros(15)
        d[j] = PERTURB[j]
        # One-sided physical derivatives at the no-dissipation boundary.
        lo, hi = par - d, par + d
        if j in (13, 14):
            lo[j] = max(0.0, lo[j])

        def endpoint(v):
            orbit = path(v)
            return orbit.position(dates) + orbit.attitude(dates).apply(offsets)

        return (
            1000 * np.sum((endpoint(hi) - endpoint(lo)) * los, axis=1) / (hi[j] - lo[j])
        )

    with ThreadPoolExecutor(workers) as pool:
        return np.column_stack(list(pool.map(derivative, columns)))


def solve(
    variant,
    step,
    spacing,
    workers,
    out,
    control=None,
    *,
    figure=False,
    geodetic=0,
    label=None,
):
    if field_ppn() != (1, 1):
        raise ValueError("This propagation requires the unit 1PN coefficients")
    iers.conf.auto_download = False
    early = [p for p in points.read() if p.utc < points.SPLIT]
    nights = [p.utc[:10] for p in early]
    counts = Counter(nights)
    weights = np.array([1 / np.sqrt(counts[day]) for day in nights])
    obs = np.array([float(p.time_s) for p in early])
    legacy = json.loads((rigid.HERE / "data/calibration.json").read_text())
    par = np.r_[legacy["parameters"], COEFF["TAUM"], 1.0]
    indices = list(range(13))
    fraction = seismic_fraction() if control == "seismic-shell" else CORE_FRACTION
    if control == "instant-tide":
        par[13] = 0.0
    if control == "pressure-only":
        par[14] = 0.0
    if variant in ("both", "mantle") and control != "instant-tide":
        indices.append(13)
    if variant in ("both", "core") and control != "pressure-only":
        indices.append(14)
    # Start with the existing nuisance-parameter Jacobian. Refresh it below.
    with np.load(rigid.HERE / "data/sensitivities.npz") as f:
        assert np.array_equal(f["utc"][: len(early)], [p.utc for p in early])
        jac = f["derivative_m"][: len(early)].copy()
    history = []
    with SPK.open(str(rigid.KERNEL)) as ep, closing(PCK.open(str(rigid.SPIN))) as pck:
        g = Geometry(ep, pck, early)
        end = float(np.ceil(max(g.epoch)) + 1)
        table = forcing(ep, spacing)
        spin = core_seed(pck, fraction=fraction)

        def path(v):
            return trajectory(
                ep,
                pck,
                variant,
                v,
                end,
                step,
                spacing,
                table,
                spin,
                fraction=fraction,
                figure=figure,
                geodetic=geodetic,
            )

        def residual(v):
            traj = path(v)
            time, dates, los = g.predict(traj.position, attitude=traj.attitude)
            return (time - obs) * points.C / 2 + v[12], dates, los

        for iteration in range(10):
            errors, dates, los = residual(par)
            cost = np.linalg.norm(errors * weights)
            refresh = iteration in (2, 6)

            columns = indices if refresh else indices[13:]
            if columns:
                new = partials(path, par, dates, los, g.reflectors, columns, workers)
                jac = new if refresh else np.column_stack((jac[:, :13], new))
            design = jac * weights[:, None]
            scales = np.linalg.norm(design, axis=0)
            lo = (
                np.array([(-par[j] if j in (13, 14) else -np.inf) for j in indices])
                * scales
            )
            hi = (
                np.array(
                    [
                        (
                            {13: LAG_MAX, 14: DRAG_MAX}[j] - par[j]
                            if j in (13, 14)
                            else np.inf
                        )
                        for j in indices
                    ]
                )
                * scales
            )
            sol = lsq_linear(
                design / scales, -errors * weights, bounds=(lo, hi), tol=1e-12
            )
            if not sol.success:
                raise ArithmeticError(sol.message)
            update = np.zeros(15)
            update[indices] = sol.x / scales
            effect = max(abs(jac @ update[indices]))
            history.append(
                {
                    "iteration": iteration,
                    "equal_night_rms_m": cost / np.sqrt(len(counts)),
                    "lag_days": par[13],
                    "drag_ratio": par[14],
                    "correction_m": effect,
                }
            )
            print(variant, history[-1], flush=True)
            if iteration >= 2 and effect < 0.025:
                break
            for scale in (1.0, 0.5, 0.25, 0.125, 0.0625):
                candidate = par + scale * update
                candidate[13:] = np.clip(
                    candidate[13:], [0.0, 0.0], [LAG_MAX, DRAG_MAX]
                )
                if np.linalg.norm(residual(candidate)[0] * weights) <= cost + 1e-5:
                    par = candidate
                    break
            else:
                if iteration >= 2 and effect < 0.10:
                    break
                if iteration >= 6:
                    raise ArithmeticError("Early calibration failed to settle")
        else:
            raise ArithmeticError("Early calibration exceeded iteration budget")
    active = [
        j
        for j in indices
        if j < 13 or (1e-7 < par[j] < {13: LAG_MAX, 14: DRAG_MAX}[j] - 1e-7)
    ]
    cols = [indices.index(j) for j in active]
    cov = rigid.covariance(jac[:, cols], errors, nights)
    meta = {
        "variant": variant,
        "training_points": len(early),
        "training_nights": len(counts),
        "last_training": early[-1].utc,
        "step": step,
        "spacing": spacing,
        "core_seed_rad_day": spin.tolist(),
        "parameters": par.tolist(),
        "active_indices": active,
        "monthly_covariance": cov.tolist(),
        "order": "12 orbit/attitude terms, bias m, lag days, friction / DE421",
        "fit_indices": indices,
        "history": history,
        "condition": float(np.linalg.cond(design / scales)),
        "conditional_material_se": {
            str(j): float(np.sqrt(cov[active.index(j), active.index(j)]))
            for j in active
            if j >= 13
        },
    }
    if control:
        meta.update(control=control, core_fraction=fraction)
    out.mkdir(exist_ok=True, parents=True)
    if label:
        meta.update(figure=figure, geodetic=geodetic)
    target = out / ((label or control or variant) + ".json")
    target.write_text(json.dumps(meta, indent=2) + "\n")
    print(
        "frozen", variant, hashlib.sha256(target.read_bytes()).hexdigest(), flush=True
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--variant", choices=VARIANTS[1:], required=True)
    p.add_argument("--step", type=float, default=0.5)
    p.add_argument("--spacing", type=float, default=0.25)
    p.add_argument("--workers", type=int, default=5)
    p.add_argument("--out", type=Path, default=WORK)
    p.add_argument(
        "--control", choices=("seismic-shell", "pressure-only", "instant-tide")
    )
    a = p.parse_args()
    solve(a.variant, a.step, a.spacing, a.workers, a.out, a.control)
