"""Independent one-link test; high-frequency site 1 emits into the modulated supply."""

import argparse
import csv
from fractions import Fraction as Q
from math import ceil
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import minimize_scalar
from scipy.special import gammaln

from gravity.quantum_exchange.triangle.full_controller.dynamics import J, OMEGA
from gravity.quantum_exchange.triangle.full_controller.study import save
from .evolution import triangle_window

HERE = Path(__file__).resolve().parent


def poisson_width(n):
    # Relative to the most probable level (whose probability is at most one).
    upper = lower = Q(1)
    radius = 0
    while True:
        radius += 1
        upper *= Q(n, n + radius)
        lower *= Q(max(n - radius + 1, 0), n)
        tail = upper / (1 - Q(n, n + radius + 1)) + lower / (
            1 - Q(max(n - radius, 0), n)
        )
        if tail <= Q(1, 10**20):
            return radius


def single(mean, width, kind, times, harmonic=True, rate=J):
    if kind == "coherent":
        width = poisson_width(mean)
    low, high = triangle_window(
        mean, width, ceil(times[-1]) * (2 if rate > J else 1), harmonic
    )
    levels = np.arange(low, high + 1)
    if kind == "coherent":
        amp = np.exp((levels * np.log(mean) - mean - gammaln(levels + 1)) / 2)
        amp[abs(levels - mean) >= width] = 0
    else:
        amp = np.maximum(width - abs(levels - mean), 0).astype(float)
    amp /= np.linalg.norm(amp)
    couplings = rate * (
        np.sqrt(levels[1:] / mean) if harmonic else np.ones(len(levels) - 1)
    )
    output = np.zeros_like(times)
    for parity in (0, 1):
        excited = levels % 2 == parity
        energies, vectors = eigh_tridiagonal(
            OMEGA * (levels - mean + excited), couplings
        )
        target = vectors[excited, :]
        initial = amp[excited, None] * target
        rho = (
            initial.T @ initial
            if kind == "fixed"
            else np.outer(initial.sum(axis=0), initial.sum(axis=0))
        )
        coefficients = rho * (target.T @ target)
        phase = np.exp(-1j * times[:, None] * energies[None, :])
        output += np.sum((phase @ coefficients) * phase.conjugate(), axis=1).real
    return output


def prescribed(times, rate=J, common=0.0):
    def rhs(t, psi):
        h = 2 * rate * np.cos(OMEGA * t - common) * np.exp(1j * OMEGA * t)
        return -1j * np.array([h * psi[1], h.conjugate() * psi[0]])

    sol = solve_ivp(
        rhs,
        (0.0, times[-1]),
        [1 + 0j, 0j],
        t_eval=times,
        method="DOP853",
        rtol=5e-12,
        atol=5e-13,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    return abs(sol.y[0]) ** 2


def fit_static(t, obs):
    def profile(rate):
        design = np.column_stack((np.ones(len(t)), np.cos(rate * t) ** 2))
        pars = np.linalg.lstsq(design, obs, rcond=None)[0]
        return np.mean((design @ pars - obs) ** 2), pars

    grid = np.linspace(0.7 * J, 1.3 * J, 121)
    best = np.argmin([profile(r)[0] for r in grid])
    fitted = minimize_scalar(
        lambda r: profile(r)[0],
        bounds=(grid[max(best - 1, 0)], grid[min(best + 1, 120)]),
        method="bounded",
        options={"xatol": 1e-14},
    )
    _, (offset, visibility) = profile(fitted.x)
    return fitted.x, offset, visibility


def compare(out):
    with (HERE / "figure_s2.csv").open() as f:
        marks = list(csv.DictReader(f))
    panels = {}
    for panel in ("static", "modulated"):
        subset = [r for r in marks if r["panel"] == panel]
        panels[panel] = [
            np.array([float(r[k]) for r in subset])
            for k in ("ns", "population", "graphic_low", "graphic_high")
        ]
    rate, offset, vis = fit_static(*panels["static"][:2])
    save(
        out / "static_calibration.csv",
        ("rate_over_2pi_MHz", "offset", "visibility", "rows"),
        [(rate * 1000 / (2 * np.pi), offset, vis, len(panels["static"][0]))],
    )
    scores = []
    residuals = []
    for cal, j, offset, visibility in (
        ("nominal", J, 0.0, 1.0),
        ("static_control", rate, offset, vis),
    ):
        for panel, (t, obs, lo, hi) in panels.items():
            reference = np.cos(j * t) ** 2 if panel == "static" else prescribed(t, j)
            averaged = reference
            models = {"prescribed": reference}
            if panel == "modulated":
                averaged = np.mean(
                    [prescribed(t, j, i * np.pi / 16) for i in range(16)], axis=0
                )
                models["phase_averaged"] = averaged
                for n, w in ((24, 24), (576, 24)):
                    for kind in ("fixed", "locked"):
                        for root in (False, True):
                            key = f"{kind}-N{n}-{'root' if root else 'flat'}"
                            models[key] = single(n, w, kind, t, root, j)
                models["coherent-N576-root"] = single(576, 24, "coherent", t, rate=j)
            for name, model in models.items():
                p = offset + visibility * model
                std = (
                    averaged
                    if name.startswith("fixed-") or name == "phase_averaged"
                    else reference
                )
                s = offset + visibility * std
                for window, t0, t1 in (("early", 20, 480), ("late", 980, 1440)):
                    mask = (t >= t0) & (t <= t1)
                    q = lambda v, a: np.quantile(v[mask], a)
                    span = lambda v: q(v, 0.9) - q(v, 0.1)
                    scores.append(
                        (
                            cal,
                            panel,
                            name,
                            window,
                            mask.sum(),
                            span(obs),
                            q(lo, 0.9) - q(hi, 0.1),
                            q(hi, 0.9) - q(lo, 0.1),
                            span(p),
                            np.mean((p[mask] - obs[mask]) ** 2) ** 0.5,
                        )
                    )
                for ti, y, v, z in zip(t, obs, p, s):
                    residuals.append(
                        (cal, panel, name, ti, y, v, z, v - y, z - y, v - z)
                    )
    save(
        out / "single_link.csv",
        (
            "calibration",
            "panel",
            "model",
            "window",
            "rows",
            "measured_span",
            "graphic_low_span",
            "graphic_high_span",
            "model_span",
            "raw_rms",
        ),
        scores,
    )
    save(
        out / "single_link_residuals.csv",
        (
            "calibration",
            "panel",
            "model",
            "ns",
            "observed",
            "prediction",
            "classical",
            "prediction_minus_observed",
            "classical_minus_observed",
            "prediction_minus_classical",
        ),
        residuals,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/triangle-oscillator"))
    out = parser.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    compare(out)
