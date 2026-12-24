"""Profile an antiphased hydrogen spectrum on the ESI detector pixels."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize

from ...strong_fall.moving_shell.stress.spectra import atmosphere
from .orbit import C_KMS, early_clock

T0, P = early_clock()
K1 = 616.9
FRACTION = 0.037
LINES = [(4101.734, 51.0), (4340.472, 61.0), (4861.333, 76.0)]


def phase(bjd):
    return ((bjd - T0) * 86400 / P) % 1


def fit_linear(design, value, weight):
    # Independent weighted fit in every exposure and spectral window.
    weighted = design * weight[:, :, None]
    gram = np.swapaxes(weighted, 1, 2) @ design
    rhs = np.einsum("ijk,ij->ik", weighted, value)
    return np.linalg.solve(gram, rhs[:, :, None])[:, :, 0]


def synth(x, raw, centre, span, sigma, register):
    if register:
        core = abs(x - centre) < 4
        measured = x[core][np.argmin(raw[core])]
        x = x * (centre / measured)
    grid = np.arange(centre - 1.6 * span, centre + 1.6 * span, 0.13)
    profile = gaussian_filter1d(np.interp(grid, x, raw), sigma / 0.13)
    wing = abs(grid - centre) > span * 0.98
    continuum = np.polyval(
        np.polyfit((grid[wing] - centre) / span, profile[wing], 1),
        (grid - centre) / span,
    )
    return grid, 1 - profile / continuum


class Line:
    def __init__(self, dataset, grid, obs, centre, width, aperture, register=True):
        x = dataset["wave"][obs]
        use = np.any(abs(x - centre) < width, axis=0)
        self.wave = x[:, use]
        counts = dataset["wide" if aperture == "wide" else "flux"][obs][:, use]
        variance = dataset["wide_variance" if aperture == "wide" else "variance"][obs][
            :, use
        ]
        pos = (self.wave - centre) / width
        wings = (abs(pos) > 0.60) & (abs(pos) < 1.0)
        self.scale = np.nanmedian(np.where(wings, counts, np.nan), axis=1)
        self.scale = np.maximum(np.nanmedian(self.scale) * 0.06, self.scale)
        self.obs = counts / self.scale[:, None]
        self.weight = (abs(pos) < 1.0) * self.scale[:, None] ** 2 / variance
        self.base = np.stack((np.ones_like(pos), pos), axis=2)
        w, primary, secondary = grid
        resolution = 1.18 * np.median(np.diff(self.wave, axis=1))
        self.primary = synth(w, primary, centre, width, resolution, register)
        self.secondary = synth(w, secondary, centre, width, resolution, register)

    def absorption(self, template, velocity):
        x, y = template
        return np.interp(self.wave / (1 + velocity[:, None] / C_KMS), x, y)

    def design(self, v, curvature=False, shift=False):
        a = self.absorption(self.primary, v)
        cols = [self.base[:, :, 0], self.base[:, :, 1], a]
        if curvature:
            cols.append(self.base[:, :, 1] ** 2)
        if shift:
            cols.append(
                10
                * (
                    self.absorption(self.primary, v + 5)
                    - self.absorption(self.primary, v - 5)
                )
            )
        return np.stack(cols, axis=2)

    def condition(self, v):
        d = self.design(v)
        coeff = fit_linear(d, self.obs, self.weight)
        res = self.obs - np.einsum("ijk,ik->ij", d, coeff)
        # One fixed impulse mask. Every primary and secondary trial sees identical pixels.
        self.weight *= abs(res * np.sqrt(self.weight)) < 6

    def residual(self, v, curvature=False, shift=False):
        d = self.design(v, curvature, shift)
        coeff = fit_linear(d, self.obs, self.weight)
        res = self.obs - np.einsum("ijk,ik->ij", d, coeff)
        return res, d, coeff


def clustered_error(loss_by_exposure, theta, groups):
    # Sandwich covariance from profiled chi-squared. Each orbital cycle is a noise cluster.
    h = 2.0
    eye = h * np.eye(len(theta))
    theta = np.array(theta)

    def total(point):
        return loss_by_exposure(point).sum()

    gradients = np.stack(
        [
            (loss_by_exposure(theta + z) - loss_by_exposure(theta - z)) / (2 * h)
            for z in eye
        ],
        axis=1,
    )
    curvature = np.array(
        [
            [
                (
                    total(theta + u + v)
                    - total(theta + u - v)
                    - total(theta - u + v)
                    + total(theta - u - v)
                )
                / (4 * h * h)
                for v in eye
            ]
            for u in eye
        ]
    )
    cluster = np.array([gradients[groups == j].sum(axis=0) for j in np.unique(groups)])
    matrix = np.linalg.solve(curvature, cluster.T)
    cov = matrix @ matrix.T * len(cluster) / (len(cluster) - 1)
    amplitude_gradient = np.r_[0.0, theta[1:] / np.hypot(*theta[1:])]
    return float(np.sqrt(amplitude_gradient @ cov @ amplitude_gradient))


def primary_fit(lines, sinp, cosp, mask, groups, fixed=None):
    def losses(theta):
        velocity = theta[0] - theta[1] * sinp + theta[2] * cosp
        sums = np.zeros(len(sinp))
        for line in lines:
            res, _, _ = line.residual(velocity)
            sums += (res**2 * line.weight).sum(axis=1)
        return sums[mask]

    def score(theta):
        return losses(theta).sum()

    initial = [0, K1, 0] if fixed is None else fixed
    best = minimize(
        score,
        initial,
        method="Nelder-Mead",
        options={
            "initial_simplex": np.array(
                [
                    initial,
                    np.add(initial, [35, 0, 0]),
                    np.add(initial, [0, 45, 0]),
                    np.add(initial, [0, 0, 35]),
                ]
            ),
            "xatol": 0.08,
            "fatol": 0.001,
        },
    )
    if not best.success:
        raise ArithmeticError(best.message)
    g, s, c = best.x
    return dict(
        gamma=float(g),
        sine=float(s),
        cosine=float(c),
        amplitude=float(np.hypot(s, c)),
        cluster_sd=clustered_error(losses, best.x, groups[mask]),
        chi2=float(best.fun),
    )


def prepared(lines, velocity, curvature, shift):
    output = []
    for line in lines:
        res, d, coeff = line.residual(velocity, curvature, shift)
        gram = np.swapaxes(d * line.weight[:, :, None], 1, 2) @ d
        proj = np.linalg.solve(gram, np.swapaxes(d * line.weight[:, :, None], 1, 2))
        cont = coeff[:, 0, None] + coeff[:, 1, None] * line.base[:, :, 1]
        if curvature:
            cont += coeff[:, 3, None] * line.base[:, :, 1] ** 2
        output.append((line, res, d, proj, cont))
    return output


def secondary_templates(prep, v):
    result = []
    for line, res, d, proj, cont in prep:
        signal = -cont * line.absorption(line.secondary, v)
        coeff = (proj @ signal[:, :, None])[:, :, 0]
        signal -= np.einsum("ijk,ik->ij", d, coeff)
        result.append(signal)
    return result


def profile(prep, sinp, gamma, velocities, rows=None, select=None):
    # For each trial store the residual dot product and squared template norm per exposure.
    if rows is None:
        rows = np.ones(len(sinp), bool)
    dot, norm = [], []
    for k in velocities:
        templates = secondary_templates(prep, gamma + k * sinp)
        inner = np.array(
            [(z * p[1] * p[0].weight).sum(axis=1) for z, p in zip(templates, prep)]
        )
        square = np.array(
            [(z * z * p[0].weight).sum(axis=1) for z, p in zip(templates, prep)]
        )
        inds = range(len(prep)) if select is None else select
        dot.append(inner[list(inds)][:, rows].sum(axis=0))
        norm.append(square[list(inds)][:, rows].sum(axis=0))
    return np.asarray(dot), np.asarray(norm)


def summarize(vel, dot, norm, light):
    d, b = dot.sum(axis=1), norm.sum(axis=1)
    chi = light**2 * b - 2 * light * d
    free = np.maximum(0, d) / b
    best = np.argmin(chi)
    chi_free = -b * free**2
    return dict(
        fixed_best_kms=float(vel[best]),
        fixed_delta_over_scan=float(np.ptp(chi)),
        fixed_chi2_minus_single_at_best=float(chi[best]),
        free_best_kms=float(vel[np.argmin(chi_free)]),
        free_best_fraction=float(free[np.argmin(chi_free)]),
        free_chi2_minus_single=float(chi_free.min()),
        curve_fixed_minus_single=chi.tolist(),
        curve_free_minus_single=chi_free.tolist(),
    )


def separation(prep, sinp, gamma, k, alt, flux=FRACTION):
    curves = [secondary_templates(prep, gamma + v * sinp) for v in (k, alt)]
    info = np.array(
        [
            np.sum((flux * (a - b)) ** 2 * p[0].weight, axis=1)
            for a, b, p in zip(*curves, prep)
        ]
    )
    return np.sqrt(info.sum()), info


def analyze(
    out,
    gridpath,
    prefix="esi",
    aperture="default",
    curvature=False,
    shift=False,
    stationary_mask=False,
    register=True,
):
    meta = list(csv.DictReader((out / (prefix + "-exposures.csv")).open()))
    bjd = np.array([float(r["mid_bjd_tdb"]) for r in meta])
    phases = phase(bjd)
    keep = np.minimum(abs(phases - 0.5), np.minimum(phases, 1 - phases)) > 0.07
    ph = phases[keep]
    sinp, cosp = np.sin(2 * np.pi * ph), np.cos(2 * np.pi * ph)
    day = np.floor(bjd[keep] - 0.5).astype(int)
    w, t, g, models = atmosphere.load(gridpath)
    interp = atmosphere.interpolate(t, g, models)
    grid = (w, interp([[16530, 6.76]])[0], interp([[8700, 7.83]])[0])
    data = np.load(out / (prefix + ".npz"))
    lines = [Line(data, grid, keep, c, width, aperture, register) for c, width in LINES]
    for line in lines:
        line.condition(0 * sinp if stationary_mask else -K1 * sinp)
    orbit_ids = np.floor((bjd[keep] - T0) * 86400 / P).astype(int)
    primary_by_night = {}
    gamma = np.zeros(len(ph))
    for n in np.unique(day):
        m = day == n
        best = primary_fit(lines, sinp, cosp, m, orbit_ids)
        primary_by_night[str(n)] = best
        gamma[m] = best["gamma"]
    primary = primary_fit(
        lines,
        sinp,
        cosp,
        np.ones(len(ph), bool),
        orbit_ids,
        fixed=[0.0, 0.0, 0.0] if stationary_mask else None,
    )
    prep = prepared(lines, gamma - K1 * sinp, curvature, shift)
    # A separate +20 km/s is a sensitivity assumption about differential photospheric shifts.
    gamma += 20.0
    ks = np.unique(np.r_[np.arange(0.0, 701.0, 5), 305.0, 315.247, 331.1])
    dot, norm = profile(prep, sinp, gamma, ks)
    result = summarize(ks, dot, norm, FRACTION)
    for k in ("curve_fixed_minus_single", "curve_free_minus_single"):
        result[k] = np.round(result[k], 7).tolist()
    dist, info = separation(prep, sinp, gamma, 305, 331.1)
    dist2, _ = separation(prep, sinp, gamma, 315.247, 331.1)
    idx = {v: np.flatnonzero(ks == v)[0] for v in (305.0, 315.247, 331.1)}
    k_a, k_b = idx[305.0], idx[331.1]
    measured_diff = FRACTION**2 * (norm[k_b] - norm[k_a]) - 2 * FRACTION * (
        dot[k_b] - dot[k_a]
    )
    order = np.floor((bjd[keep] - T0) * 86400 / P).astype(int)
    block = np.array([sum(measured_diff[order == o]) for o in np.unique(order)])
    rng = np.random.default_rng(651)
    # Cluster uncertainty of the observed difference, preserving each orbit's phase sampling.
    replicas = np.zeros(2000)
    for n in np.unique(day):
        orbit_ids = np.unique(order[day == n])
        blocks = np.array(
            [sum(measured_diff[(order == o) & (day == n)]) for o in orbit_ids]
        )
        replicas += rng.choice(blocks, (len(replicas), len(blocks))).sum(axis=1)
    # Inject a known spectrum into primary-subtracted data; a second run removes the real residual.
    inject = secondary_templates(prep, gamma + 331.1 * sinp)
    injected_dot = []
    for v in ks:
        templates = secondary_templates(prep, gamma + v * sinp)
        injected_dot.append(
            sum(np.sum(s * z * p[0].weight) for s, z, p in zip(templates, inject, prep))
        )
    cross = np.array(injected_dot)
    B = norm.sum(axis=1)
    D = dot.sum(axis=1)
    injection = {}
    for mult in (1, 5):
        a = FRACTION * mult
        noise_free = a * a * (B - 2 * cross)
        observed = noise_free - 2 * a * D
        injection[str(mult)] = {
            "on_noiseless_kms": float(ks[np.argmin(noise_free)]),
            "added_to_real_residuals_kms": float(ks[np.argmin(observed)]),
        }
    n_weights = sum(np.sum(line.weight > 0) for line in lines)
    quiet_chi = sum(np.sum(res * res * p.weight) for p, res, *_ in prep)
    return dict(
        laboratory_cores=register,
        stationary_mask=stationary_mask,
        exposures=len(meta),
        used=len(ph),
        aperture=aperture,
        quadratic=curvature,
        shift_per_exposure=shift,
        primary=primary,
        primary_by_night=primary_by_night,
        per_night={
            str(n): summarize(ks, dot[:, day == n], norm[:, day == n], FRACTION)[
                "fixed_best_kms"
            ]
            for n in np.unique(day)
        },
        light_fraction=FRACTION,
        rival_kms=[305, 331.1],
        template_distance=float(dist),
        template_distance_315_to_331=float(dist2),
        rival_distance_by_line=np.sqrt(info.sum(axis=1)).tolist(),
        chi2_331_minus_305=float(measured_diff.sum()),
        orbit_cluster_sd=float(replicas.std(ddof=1)),
        n_orbit_clusters=len(block),
        gaussian_chi2_per_dof=float(
            quiet_chi / (n_weights - len(ph) * len(lines) * (3 + curvature + shift))
        ),
        injections=injection,
        velocities_kms=ks.tolist(),
        **result,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--grid", type=Path, required=True)
    a = p.parse_args()
    checks = [
        ("esi", "default", False, False),
        ("esi", "wide", False, False),
        ("esi", "default", True, False),
        ("esi", "default", False, True),
        ("comparison", "default", False, False),
    ]
    results = {}
    for prefix, aperture, curve, shift in checks:
        key = f"{prefix}-{aperture}-" + (
            "curved" if curve else "shift" if shift else "linear"
        )
        result = analyze(a.out, a.grid, prefix, aperture, curve, shift)
        results[key] = result
        print(
            key,
            result["primary"],
            result["fixed_best_kms"],
            result["template_distance"],
            flush=True,
        )
    results["stationary-start"] = analyze(a.out, a.grid, stationary_mask=True)
    results["tabulated-cores"] = analyze(a.out, a.grid, register=False)
    (a.out / "profiles.json").write_text(json.dumps(results, indent=2) + "\n")
