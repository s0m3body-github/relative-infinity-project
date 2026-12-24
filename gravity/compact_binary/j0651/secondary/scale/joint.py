"""Profile a measured primary velocity and an independent atmospheric gravity against the Gemini fluxes."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
from ..quadrature import geometry as geo
from . import physical, surface

HERE = Path(__file__).parent
OPTICS = HERE.parent / "quadrature"
SHAPES = ("roche", "free_modulation", "gravity_darkening")


def read(path):
    return json.loads(path.read_text())


def inputs(shape):
    obj = geo.Photometry(OPTICS / "data/gemini-photometry.csv")
    archive = read(OPTICS / "results" / (shape + "-geometry.json"))
    for i, sc in enumerate(archive["noise_scales"]):
        obj.sd[obj.block == i] *= sc
    return obj, archive["configuration"], archive["best"]


def configurations(out):
    spec = read(out / "sloan-nominal.json")["fit"]
    control = read(out / "spectral-controls.json")
    rv = read(out / "velocities.json")["later_90s"]
    k = rv["fit"]["amplitude"]
    sd = rv["delete_sd"]
    jks = np.sqrt(control["jackknife_covariance_TkK_logg"][1][1])
    g = spec["params"][1]
    return {
        "sloan": (k, sd, g, jks),
        "pixel_errors": (k, rv["fit"]["formal_sd"], g, spec["errors"][1]),
        "spherical": (k, sd, g, jks),
        "hermes_keck": (616.6, 13.9, 6.76, 0.04),
        "brown_later_mmt": (k, sd, 6.79, 0.04),
        "gianninas_keck": (616.6, 13.9, 6.81, 0.05),
        "quadrature_mmt": (616.6, 13.9, 6.83, 0.04),
        "stationary_sloan": (
            k,
            sd,
            *[
                read(out / "sloan-stationary_single.json")["fit"][name][1]
                for name in ("params", "errors")
            ],
        ),
        "curved_sloan": (
            k,
            sd,
            read(out / "sloan-curved.json")["fit"]["params"][1],
            jks,
        ),
        "openwd_sloan": (
            k,
            sd,
            read(out / "sloan-openwd.json")["fit"]["params"][1],
            jks,
        ),
    }


def predicted_pressure(t, k2, shape=True):
    shift = surface.calibration(t[0], t[9] / k2, t[2])["log_shift"] if shape else 0.0
    return physical.log_gravity(k2, geo.P, t[0], t[2]) + shift


def run_one(spec, out):
    shape, source = spec
    data, var, seed = inputs(shape)
    k, sd, g, sg = configurations(out)[source]
    data.rv_centre = k
    data.rv_sd = sd
    if source.startswith("sloan") or source in ("pixel_errors", "spherical"):
        pts = np.array(read(out / "spectral-controls.json")["profile"])
        v = read(out / "sloan-nominal.json")["fit"]
        score = (
            np.sign(pts[:, 0] - g)
            * np.sqrt(np.maximum(0, (pts[:, 1] - v["chi2"]) / (v["chi2"] / v["dof"])))
            * v["errors"][1]
            / sg
        )
        prof = PchipInterpolator(pts[:, 0], score)

        def gravity_z(x):
            bound = np.clip(x, pts[0, 0], pts[-1, 0])
            return float(prof(bound) + prof(bound, 1) * (x - bound))

    else:

        def gravity_z(x):
            return (x - g) / sg

    def calibration(t, k2):
        return gravity_z(predicted_pressure(t, k2, source != "spherical"))

    start = [*seed["theta"], seed["k2"]]
    opt = geo.fit(data, None, var, start, calibration=calibration)
    # The free-brightness case is weakly determined; start the optical fit on each side as a check.
    alts = [
        geo.fit(data, None, var, [*seed["theta"], v], calibration=calibration)
        for v in (260.0, 400.0)
    ]
    opt = min([opt, *alts], key=lambda r: r["chi2"])
    witnesses = {
        law: geo.witness(data, None, var, opt, law, calibration=calibration)
        for law in ("reference", "candidate", "quarter")
    }
    for w in witnesses.values():
        w["logg"] = predicted_pressure(w["theta"], w["k2"], source != "spherical")
    rates = {law: [geo.rate(opt, law, s) for s in (1, 0)] for law in witnesses}
    grid = []
    if source in ("sloan", "hermes_keck", "brown_later_mmt", "gianninas_keck"):
        for trial in np.unique(
            np.r_[
                np.arange(220.0, 501.0, 10.0),
                312.0,
                318.43147,
                331.1,
                346.33479,
                opt["k2"],
            ]
        ):
            f = geo.fit(data, trial, var, opt["theta"], calibration=calibration)
            grid.append(
                [
                    float(trial),
                    f["chi2"] - opt["chi2"],
                    f["theta"][0],
                    f["theta"][2],
                    predicted_pressure(f["theta"], trial),
                    f["theta"],
                ]
            )
    return dict(
        shape=shape,
        source=source,
        input=dict(k1=k, k1_sd=sd, logg=g, logg_sd=sg),
        optical=opt,
        logg=predicted_pressure(opt["theta"], opt["k2"], source != "spherical"),
        rates=rates,
        clock=witnesses,
        profile_fields=[
            "K2",
            "excess_chi2",
            "r1",
            "incl",
            "predicted_logg",
            "optical_parameters",
        ],
        profile=grid,
    )


def design_one(spec, out):
    sd, rho, k2 = spec
    data, var, seed = inputs("roche")
    rv = read(out / "velocities.json")["later_90s"]
    data.rv_centre = rv["fit"]["amplitude"]
    data.rv_sd = sd

    def cal(t, k):
        return ((k - k2) / 2 - rho * (t[9] - data.rv_centre) / sd) / np.sqrt(
            1 - rho * rho
        )

    opt = geo.fit(data, None, var, [*seed["theta"], k2], calibration=cal)
    return dict(
        k1=data.rv_centre,
        sd1=sd,
        k2=k2,
        sd2=2.0,
        rho=rho,
        clock={
            law: geo.witness(data, None, var, opt, law, calibration=cal)
            for law in ("reference", "candidate")
        },
    )


def run(out, workers):
    configs = configurations(out)
    rv = read(out / "velocities.json")["later_90s"]
    specs = [
        (shape, name)
        for shape in SHAPES
        for name in configs
        if shape != "gravity_darkening" or name in ("sloan", "hermes_keck")
    ]
    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(partial(run_one, out=out), specs))
        future = list(
            pool.map(
                partial(design_one, out=out),
                [
                    (sd, rho, k)
                    for sd in (5.0, rv["delete_sd"])
                    for rho in (-0.75, 0.0, 0.75)
                    for k in (312.0, 346.33479, 350.0)
                ],
            )
        )
    (out / "joint-pressure.json").write_text(json.dumps(results, indent=2) + "\n")
    (out / "paired-velocity-design.json").write_text(
        json.dumps(future, indent=2) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workers", type=int, default=5)
    a = p.parse_args()
    run(a.out, a.workers)
