"""Fit the published phase residuals and bound the information in a frozen mass change."""

import numpy as np
from scipy.spatial import cKDTree

from . import orbit


def wave(radius, z, phi):
    return sum(
        4 * radius * z**k * np.cos(k * (phi - np.pi / 2)) / k for k in range(3, 13)
    )


def read_panel(folder, panel):
    return np.genfromtxt(
        folder / f"timing-{panel}.csv",
        delimiter=",",
        names=True,
        dtype=None,
        encoding="utf-8",
    )


def fit(rows, epochs=None):
    tel = rows["telescope"]
    phi = rows["phase_cycles"] * 2 * np.pi
    sigma = rows["sigma_us"] * 1000
    y = rows["residual_us"] * 1000
    # Figure S6 is a post-fit residual with the 2013 Shapiro curve removed.
    z0 = np.tan(np.arcsin(0.64546) / 2)
    restored = y + wave(847.18, z0, phi)
    cols = [(tel == t).astype(float) for t in np.unique(tel)]
    cols.extend([np.sin(phi), np.cos(phi), np.sin(2 * phi), np.cos(2 * phi)])
    if epochs is not None:
        t = (epochs - 55500) / 365.25
        # Spin frequency and derivative, ascending node/period/period derivative,
        # slowly changing projected semimajor axis and annual astrometric errors.
        cols.extend(
            [
                t,
                t * t,
                t * np.cos(phi),
                t * t * np.cos(phi),
                t * np.sin(phi),
                np.sin(2 * np.pi * t),
                np.cos(2 * np.pi * t),
            ]
        )
    x = np.array(cols).T / sigma[:, None]

    def project(v):
        b = v / sigma
        return b - x @ np.linalg.lstsq(x, b, rcond=None)[0]

    h3 = []
    squares = []
    model = []
    for mass in orbit.MASSES:
        r, z = orbit.parameters(mass)
        m = wave(r, z, phi)
        g = project(m / (r * z**3))
        obs = project(restored)
        h3.append(
            dict(
                value_ns=float(obs @ g / (g @ g)),
                sigma_ns=float(1 / np.linalg.norm(g)),
                without_restoring_2013_curve_ns=float(project(y) @ g / (g @ g)),
            )
        )
        squares.append(float(np.linalg.norm(project(restored - m)) ** 2))
        model.append(m)
    diff = project(model[1] - model[0])
    # Free scale purely for checking Fig S6's uncertainty calibration.
    return dict(
        n=len(rows),
        dof=len(rows) - np.linalg.matrix_rank(x).item(),
        raw_weighted_rms_us=float(
            np.sqrt(np.average(y * y, weights=1 / sigma**2)) / 1000
        ),
        fixed_mass_chi2=squares,
        light_minus_heavy_chi2=squares[1] - squares[0],
        fixed_mass_separation_sigma=float(np.linalg.norm(diff)),
        free_h3_ns=h3,
    )


def near_epochs(phase, epoch, tolerance):
    """Use a plotted phase only when all compatible error bars date it to within 0.5 d."""
    matched = np.full(len(phase), np.nan)
    for name in set(phase["telescope"]):
        idx = np.flatnonzero(phase["telescope"] == name)
        frame = epoch[epoch["telescope"] == name]

        def endpoints(rows):
            y, s = rows["bar_mid_us"], rows["sigma_us"]
            return np.array([y - s, y + s]).T

        tree = cKDTree(endpoints(frame))
        candidates = tree.query_ball_point(endpoints(phase[idx]), tolerance, p=np.inf)
        for pos, possible in zip(idx, candidates):
            if not possible:
                raise ValueError(f"No compatible date for {name} row {pos}")
            date = frame["approx_mjd"][possible]
            if np.ptp(date) < 0.5:
                matched[pos] = (date.min() + date.max()) / 2
    return matched


def run(folder):
    phase, epoch = (read_panel(folder, p) for p in ("phase", "epoch"))
    primary = fit(phase)
    via_bars = phase.copy()
    via_bars["residual_us"] = phase["bar_mid_us"]
    singles = {
        name: fit(phase[phase["telescope"] == name])
        for name in sorted(set(phase["telescope"]))
    }
    timed = {}
    for tol in (0.32, 0.50):
        dates = near_epochs(phase, epoch, tol)
        good = np.isfinite(dates)
        timed[str(tol)] = fit(phase[good], dates[good])
    heavy, light = [orbit.parameters(m) for m in orbit.MASSES]
    max_terms = sum(
        4 * abs(light[0] * light[1] ** k - heavy[0] * heavy[1] ** k) / k
        for k in range(3, 13)
    )
    errors = sum(orbit.tail(*p, 12) for p in (heavy, light))
    worst = max_terms + errors
    min_sigma = (
        phase["sigma_us"] * 1000 - 200
    )  # sensitivity to graphical half-height error
    assert min(min_sigma) > 0
    return dict(
        all=primary,
        using_bar_midpoints=fit(via_bars),
        by_telescope=singles,
        dated_subsets=timed,
        conjunction_difference_ns=float(
            wave(*light, np.pi / 2) - wave(*heavy, np.pi / 2)
        ),
        opposite_difference_ns=float(
            wave(*light, 3 * np.pi / 2) - wave(*heavy, 3 * np.pi / 2)
        ),
        uniform_model_difference_bound_ns=worst,
        total_tail_ns=errors,
        any_phases_diagonal_separation_upper_sigma=float(
            worst * np.linalg.norm(1 / min_sigma)
        ),
        min_plotted_error_us=float(min(phase["sigma_us"])),
        phase_counts={t: r["n"] for t, r in singles.items()},
    )
