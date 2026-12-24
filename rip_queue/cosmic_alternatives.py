"""One quiet initial field for the distance ruler, sky, molecular lines and today's clock."""

import shutil
import sys
import tempfile
from math import log1p
from pathlib import Path
import numpy as np
from cosmology.expansion_rate.acoustic import distances
from cosmology.expansion_rate.acoustic.recombination import evolve, reservoir
from cosmology.expansion_rate.acoustic.recombination.scalar import (
    dynamics,
    records as methanol,
)
from cosmology.expansion_rate.acoustic.recombination.supplies import (
    fit_oscillator,
    oscillator,
)
from cosmology.expansion_rate.acoustic.recombination.supplies.growth import (
    analyse,
    conditioning,
    records,
    spectra,
)
from .science import dataset, evidence, verdict, work


def calibrated_inputs(scale, axis):
    label = {"high": "galaxy electron", "red": "red-giant electron"}[scale]
    names, mean, cov = evolve.controls(label)

    def pars(v):
        return dict(zip(names, map(float, v), strict=True))

    if axis == 0:
        return [("central", pars(mean))]
    shift = np.linalg.cholesky(cov)[:, axis - 1]
    return [(f"{names[axis-1]}{s:+d}", pars(mean + s * shift)) for s in (-1, 1)]


def initial_excess(level):
    return level / 40


class Solver(evolve.Solver):
    def __init__(self, src, folder, binary):
        exe = folder / binary
        if not exe.exists():
            shutil.copyfile(src / binary, exe)
            exe.chmod(0o750)
        super().__init__(exe, folder / binary.removesuffix(".bin"), threads=1)
        self.tables = src

    def execute(self, config, folder):
        return super().execute({**config, "base_path": str(self.tables)}, folder)


def bands(spec, control, nl, obs, fid, k, window):
    des = conditioning.forecast(obs["desi"], analyse.designs(spec, fid, k, window))
    _, act, linear = analyse.lens_cl(spec, control, nl, obs["act"])
    result = {}
    for key, values, cov in [
        ("desi", des["predicted"], des["measurement_cov"]),
        ("act", act, obs["act"]["measurement_cov"]),
    ]:
        residual = np.subtract(values, obs[key]["observed"])
        result[key] = dict(
            prediction=values,
            residual=residual.tolist(),
            chi2=analyse.squared(residual, cov),
            measurement_cov=cov,
        )
    result["act"]["linear"] = linear
    return result


def field_readings(
    p,
    mass,
    curvature,
    amp,
    displacement,
    fine,
    bg,
    sky,
    ctrl,
    nl,
    obs,
    fid,
    k,
    window,
    rows,
    cov,
    *,
    local_field=False,
):
    measured = [v.value for v in rows]
    n, step = (4096, 0.04) if fine else (1024, 0.16)
    r = fit_oscillator.curve(bg, p, mass, curvature, amp, n, step)
    f = spectra.spectrum(sky, None, p, mass, curvature, r, refined=fine)
    spec = spectra.read_spectrum(f)
    z, x, v = spectra.columns(
        f.parent / "out_background.dat", ["z", "phi_scf", "phi'_scf"]
    )
    drift = (
        -curvature
        * x[-1]
        * v[-1]
        / (1 + curvature * x[-1] ** 2 / 2)
        * 299792458
        / oscillator.MPC_M
        * oscillator.YEAR_S
        * 1e17
    )
    xa = float(np.interp(dynamics.ABSORBER_Z, z[::-1], x[::-1]))
    slope = (log1p(curvature * xa**2 / 2) - log1p(curvature * x[-1] ** 2 / 2)) * 1e7

    def acoustic(s):
        predicted = distances.predictions(
            rows, [p["H0"], p["omegam"], float(s["rdrag"])]
        )
        d = np.subtract(predicted, measured)
        return dict(
            ruler_Mpc=float(s["rdrag"]),
            prediction=list(predicted),
            residual=d.tolist(),
            chi2=analyse.squared(d, cov),
        )

    heat = (
        float(
            reservoir.release(str(r["q_vis"]), str(p["omegabh2"]), str(p["YHe"]), 50)[
                "y_if_all"
            ]
        )
        * 1e6
    )
    result = dict(
        inputs=p,
        shift=displacement,
        refined=fine,
        acoustic=acoustic(spec),
        standard_acoustic=acoustic(ctrl),
        candidate_sky=bands(spec, ctrl, nl, obs, fid, k, window),
        standard_sky=bands(ctrl, ctrl, nl, obs, fid, k, window),
        methanol=dict(
            predicted=slope,
            measured=methanol.SLOPE,
            se=methanol.SLOPE_SE,
            reference=0.0,
            independent_trajectory=r["methanol_slope"] * 1e7,
        ),
        ytterbium=dict(
            predicted=drift,
            measured=-3.1,
            se=3.4,
            reference=0.0,
            independent_trajectory=r["clock_drift_yr"] * 1e17,
        ),
        firas=dict(
            added_micro_y=0.0,
            total_micro_y=1.77,
            reference=1.77,
            limit=15.0,
            conditional_full_release_z50_micro_y=1.77 + heat,
        ),
        q_visibility=r["q_vis"],
        ledger_error_crit=r["ledger_error_crit"],
        electron_work_crit=r["electron_work_since_visibility_crit"],
        pressure_work_crit=r["pressure_work_by_field_crit"],
        background_ruler_Mpc=r["r_drag_Mpc"],
        acoustic_target_Mpc=100 * p["hrd"] / p["H0"],
    )
    if local_field:
        result["local_field"] = dict(
            amplitude=float(x[-1]),
            beta=float(curvature * x[-1] / (1 + curvature * x[-1] ** 2 / 2)),
            independent_eta=r["eta"],
        )
    return result


def run(scale, exponent, curvature, level, axis):
    mass = 10.0 ** (-exponent)
    amp = initial_excess(level)
    src = dataset("cosmic-transfer") / "build/brain-compute/parallel/cosmic"
    obs = records.archive()["observations"]
    fid = spectra.read_spectrum(src / "fiducial.npz")
    with np.load(src / "desi-window.npz") as w:
        k, window = w["k"], w["window"]
    rows, cov = distances.observations()
    out = []
    with tempfile.TemporaryDirectory(dir=work() / "scratch") as path:
        folder = Path(path)
        sky = Solver(src, folder, "class-growth.bin")
        bg = Solver(src, folder, "class-history.bin")
        for displacement, p in calibrated_inputs(scale, axis):
            ctrl = spectra.read_spectrum(src / f"{scale}-fixed-{displacement}.npz")
            nl = spectra.read_spectrum(
                src / f"{scale}-fixed-{displacement}-nonlinear.npz"
            )
            for fine in [False, True] if axis == 0 else [False]:
                out.append(
                    field_readings(
                        p,
                        mass,
                        curvature,
                        amp,
                        displacement,
                        fine,
                        bg,
                        sky,
                        ctrl,
                        nl,
                        obs,
                        fid,
                        k,
                        window,
                        rows,
                        cov,
                    )
                )
    evidence(
        "cosmic-joint",
        dict(
            scale=scale,
            mass_eV=mass,
            curvature=curvature,
            initial_excess=amp,
            initial_momentum=0,
            energy_recipient="oscillator",
            external_axis=axis,
            rows=out,
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run(sys.argv[1], *map(int, sys.argv[2:]))
