"""Fit integrated Gemini eclipse shapes and score both radiation laws on a common optical preparation."""

import argparse
import csv
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, brentq
import ellc

from .. import orbit

T0, P = orbit.early_clock()
LD = {"g": ([-0.106, 0.730], [-0.128, 0.898]), "r": ([-0.076, 0.562], [-0.099, 0.735])}
# Parameters are two fractional volume radii, inclination, two quadrature light fractions,
# three independent eclipse origins, differential eclipse delay, and primary velocity.
START = np.array([0.224, 0.086, 84.4, 0.035, 0.045, 32.0, 30.0, 30.0, 0.0, 616.9])
LO = np.array([0.15, 0.048, 72.0, 0.010, 0.012, -70.0, -70.0, -70.0, -15.0, 350.0])
HI = np.array([0.29, 0.125, 89.995, 0.10, 0.13, 70.0, 70.0, 70.0, 15.0, 910.0])
SCALE = np.array([0.025, 0.010, 3.0, 0.01, 0.01, 4.0, 4.0, 4.0, 1.0, 5.0])


@lru_cache(maxsize=256)
def templates(r1, r2, inc, q, band, shape, steps, grid, gdc):
    phase = np.arange(steps) / steps
    f1, f2 = ellc.fluxes(
        phase,
        r1,
        r2,
        1.0,
        inc,
        period=1,
        q=q,
        ld_1="sqrt",
        ld_2="sqrt",
        ldc_1=LD[band][0],
        ldc_2=LD[band][1],
        gdc_1=gdc,
        gdc_2=gdc,
        shape_1=shape,
        shape_2=shape,
        grid_1=grid,
        grid_2=grid,
        verbose=0,
    )
    # Normalize each component to its own flux at quadrature before mixing band-specific light.
    out = []
    for f in (f1, f2):
        f = np.r_[f, f[0]] / f[steps // 4]
        integral = np.r_[0.0, np.cumsum((f[:-1] + f[1:]) / (2 * steps))]
        out.append((f, integral))
    return out


def integrated(template, phase, width):
    f, integ = template
    n = len(f) - 1

    def primitive(t):
        turns = np.floor(t)
        z = (t - turns) * n
        j = np.minimum(z.astype(int), n - 1)
        d = z - j
        return (
            turns * integ[-1]
            + integ[j]
            + (f[j] * d + 0.5 * (f[j + 1] - f[j]) * d * d) / n
        )

    return (primitive(phase + width / 2) - primitive(phase - width / 2)) / width


class Photometry:
    def __init__(
        self, path, aperture=5, ensemble=False, use_sequence=False, quality=True
    ):
        with path.open() as stream:
            rows = list(csv.DictReader(stream))
        self.filter = np.array([r["filter"] for r in rows])
        self.date = np.array([r["utstart"][:10] for r in rows])
        self.nights, self.night = np.unique(self.date, return_inverse=True)
        self.groups, self.block = np.unique(
            np.char.add(self.date, self.filter), return_inverse=True
        )

        def col(key):
            return np.array([float(r[key]) for r in rows])

        self.bjd = col("mid_bjd_tdb")

        # Preserve both timestamp conventions printed by these 2012 GMOS frames.
        def seconds(label):
            h, m, s = label.split("T")[-1].split(":")
            return 3600 * int(h) + 60 * int(m) + float(s)

        self.header_offset = np.array(
            [seconds(r["utstart"]) - seconds(r["ut_sequence"]) for r in rows]
        )
        if use_sequence:
            self.bjd = self.bjd - self.header_offset / 86400
        self.phase = ((self.bjd - T0) * 86400 / P) % 1
        self.cycle = np.floor((self.bjd - T0) * 86400 / P + 0.5).astype(int)
        self.width = col("exptime") / P
        src = col(f"flux_0_{aperture:g}")
        comp = col(f"flux_1_{aperture:g}")
        cerr = col(f"error_1_{aperture:g}")
        if ensemble:
            comp = sum(col(f"flux_{j}_{aperture:g}") for j in (2, 3, 4))
            cerr = np.sqrt(sum(col(f"error_{j}_{aperture:g}") ** 2 for j in (2, 3, 4)))
        self.y = src / comp
        self.sd = self.y * np.hypot(col(f"error_0_{aperture:g}") / src, cerr / comp)
        self.drift = np.ones(len(src))
        for j in range(len(self.groups)):
            use = self.block == j
            med = np.median(self.y[use])
            self.y[use] /= med
            self.sd[use] /= med
            self.drift[use] = (self.bjd[use] - np.mean(self.bjd[use])) / np.ptp(
                self.bjd[use]
            )
        self.initial_sd = self.sd.copy()
        self.use = np.ones(len(rows), bool)
        self.names = np.array([r["filename"] for r in rows])
        self.rv_centre = 616.9
        self.rv_sd = 5.0
        if quality:
            xy = np.stack(
                [col("target_minus_ref_x"), col("target_minus_ref_y")], axis=1
            )
            for j in range(len(self.groups)):
                m = self.block == j
                self.use[m] = (
                    np.linalg.norm(xy[m] - np.median(xy[m], axis=0), axis=1) <= 1.5
                )

    def design_matrix(self, theta, k2, variant):
        r1, r2, inc, lg, lr = theta[:5]
        p = self.phase - theta[5:8][self.night] / P
        k1 = theta[9]
        shape = variant.get("shape", "roche")
        extra = variant.get("extra", False)
        model = np.empty(len(p))
        for band, light in [("g", lg), ("r", lr)]:
            use = self.filter == band
            curves = templates(
                r1,
                r2,
                inc,
                k1 / k2,
                band,
                shape,
                variant.get("steps", 512),
                variant.get("grid", "sparse"),
                variant.get("gdc", 0.36),
            )
            model[use] = (1 - light) * integrated(
                curves[0], p[use], self.width[use]
            ) + light * integrated(curves[1], p[use] - theta[8] / P, self.width[use])
        design = []
        for j in range(len(self.groups)):
            a = model * (self.block == j)
            design.extend([a, a * self.drift])
        for band in ("g", "r"):
            m = self.filter == band
            design.extend(
                [
                    m * np.sin(2 * np.pi * p) * np.sinc(self.width),
                    m * np.cos(2 * np.pi * p) * np.sinc(self.width),
                ]
            )
            if extra:
                design.append(m * np.cos(4 * np.pi * p) * np.sinc(2 * self.width))
        return np.array(design).T

    def evaluate(self, theta, k2, variant):
        M = self.design_matrix(theta, k2, variant)
        use = self.use
        A = M[use] / self.sd[use, None]
        y = self.y[use] / self.sd[use]
        coef = np.linalg.lstsq(A, y, rcond=None)[0]
        return y - A @ coef, coef

    def calibrate_noise(self, variant):
        self.sd = self.initial_sd.copy()
        first = fit(self, 331.1, variant)
        resid, _ = self.evaluate(np.array(first["theta"]), 331.1, variant)
        levels = []
        for j in range(len(self.groups)):
            m = self.block == j
            r = resid[m[self.use]]
            fac = 1.4826 * np.median(abs(r - np.median(r)))
            self.sd[m] *= max(fac, 1.0)
            levels.append(max(fac, 1.0))
        return levels


def fit(data, k2, variant, start=None, edge=None, velocity=None, *, calibration=None):
    """Fit optical pixels. A finite design velocity is a separate Gaussian input."""
    free = k2 is None
    th = START.copy() if start is None else np.array(start[:10])
    length = 9 if edge else 10
    x, lo, hi, scale = (z[:length].copy() for z in (th, LO, HI, SCALE))
    if free:
        secondary0 = velocity[0] if velocity else 331.1
        if start is not None and len(start) > 10:
            secondary0 = start[10]
        x = np.r_[x, secondary0]
        lo = np.r_[lo, 220.0]
        hi = np.r_[hi, 500.0]
        scale = np.r_[scale, 10.0 if velocity else 30.0]

    def physical(par):
        secondary = par[-1] if free else k2
        if not edge:
            return par[:10], secondary
        law, spin, target = edge

        def difference(k):
            return (
                orbit.optical_decay(k, secondary, par[2], par[0], par[1], spin)[law]
                * 1e12
                - target
            )

        primary = brentq(difference, LO[9], HI[9], xtol=2e-10)
        return np.r_[par[:9], primary], secondary

    def residual(par):
        th, secondary = physical(par)
        r, _ = data.evaluate(th, secondary, variant)
        base = (
            np.r_[
                r,
                (th[9] - data.rv_centre) / data.rv_sd,
                (secondary - velocity[0]) / velocity[1],
            ]
            if velocity
            else np.r_[r, (th[9] - data.rv_centre) / data.rv_sd]
        )
        return base if calibration is None else np.r_[base, calibration(th, secondary)]

    sol = least_squares(
        residual,
        np.clip(x, lo + 0.000001, hi - 0.000001),
        bounds=(lo, hi),
        x_scale=scale,
        diff_step=1.5e-5,
        ftol=1.5e-8,
        xtol=1.5e-7,
        max_nfev=100,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    th, secondary = physical(sol.x)
    r, coef = data.evaluate(th, secondary, variant)
    n = len(r)
    return dict(
        theta=th.tolist(),
        k2=float(secondary),
        chi2=float(sol.fun @ sol.fun),
        spectroscopic_chi2=float(((th[9] - data.rv_centre) / data.rv_sd) ** 2),
        data_points=n,
        dof=len(sol.fun) - len(coef) - len(sol.x),
        coeff=coef.tolist(),
        at_bound=sol.active_mask.tolist(),
        nfev=sol.nfev,
    )


def rate(row, law, spin):
    r1, r2, inc, *_ = row["theta"]
    return (
        orbit.optical_decay(row["theta"][9], row["k2"], inc, r1, r2, spin)[law] * 1e12
    )


@lru_cache(maxsize=1)
def decay_band():
    # Optical-only fits use the four early eclipse origins, never the decay target.
    return tuple(orbit.forecast()["observed_band_1e12"])


def witness(data, k2, variant, opt, law, velocity=None, *, calibration=None):
    band = decay_band()
    low, high = rate(opt, law, 1), rate(opt, law, 0)
    if low > band[1]:
        endpoint = (law, 1, band[1])
    elif high < band[0]:
        endpoint = (law, 0, band[0])
    else:
        target = np.clip((low + high) / 2, *band)
        s = (
            brentq(lambda spin: rate(opt, law, spin) - target, 0, 1)
            if low < target < high
            else int(target == low)
        )
        return dict(
            cost=0.0, spin=s, rate=rate(opt, law, s), theta=opt["theta"], k2=opt["k2"]
        )
    start = [*opt["theta"], opt["k2"]]
    if k2 is None and calibration is not None:
        # A pressure fit can start far below the velocity needed by the old store.
        # Start an edge fit on the allowed rate surface with the calibrated primary.
        theta = opt["theta"]

        def distance(secondary):
            return (
                orbit.optical_decay(
                    theta[9], secondary, theta[2], theta[0], theta[1], endpoint[1]
                )[law]
                * 1e12
                - endpoint[2]
            )

        if distance(220.0) * distance(500.0) < 0:
            start[-1] = brentq(distance, 220.0, 500.0)
    res = fit(
        data,
        k2,
        variant,
        start,
        edge=endpoint,
        velocity=velocity,
        calibration=calibration,
    )
    delta = res["chi2"] - opt["chi2"]
    return dict(
        cost=float(delta),
        spin=endpoint[1],
        rate=rate(res, law, endpoint[1]),
        theta=res["theta"],
        k2=res["k2"],
    )


def campaign(path, config, targets):
    variant = dict(config)
    data = Photometry(
        path,
        variant.pop("aperture", 5),
        variant.pop("ensemble", False),
        variant.pop("sequence", False),
        variant.pop("quality", True),
    )
    scales = data.calibrate_noise(variant)
    best = fit(data, None, variant)
    results = {}
    for k in targets:
        opt = fit(data, k, variant, best["theta"])
        results[str(k)] = dict(
            optical=opt,
            optical_delta=opt["chi2"] - best["chi2"],
            clock={
                law: witness(data, k, variant, opt, law)
                for law in ("reference", "candidate")
            },
            rates={
                law: [rate(opt, law, s) for s in (1, 0)]
                for law in ("reference", "candidate", "quarter")
            },
        )
    return dict(
        configuration=config,
        groups=data.groups.tolist(),
        noise_scales=scales,
        omitted_centroids=data.names[~data.use].tolist(),
        header_offset_s=np.percentile(data.header_offset, [0, 50, 100]).tolist(),
        best=best,
        trials=results,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument(
        "--case",
        choices=[
            "roche",
            "free_modulation",
            "ensemble",
            "surface",
            "sequence",
            "fine",
            "wide",
            "all_five",
            "all_seven",
            "gravity_darkening",
        ],
        default="roche",
    )
    a = p.parse_args()
    settings = {
        "roche": {},
        "free_modulation": {"extra": True},
        "ensemble": {"ensemble": True},
        "surface": {"shape": "sphere", "extra": True},
        "sequence": {"sequence": True},
        "fine": {"grid": "default", "steps": 1024},
        "wide": {"aperture": 7},
        "all_five": {"quality": False},
        "all_seven": {"quality": False, "aperture": 7},
        "gravity_darkening": {"gdc": 0.60},
    }
    runs = campaign(
        a.out / "gemini-photometry.csv",
        settings[a.case],
        (
            [305.0, 318.43147, 331.1, 346.33479]
            if a.case in ("roche", "free_modulation")
            else [318.43147, 346.33479]
        ),
    )
    (a.out / (a.case + "-geometry.json")).write_text(json.dumps(runs, indent=2) + "\n")
    print(a.case, runs["best"])
