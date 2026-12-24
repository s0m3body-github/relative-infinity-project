"""Fit Mercury's initial state on early DSN passes and forecast later ranges."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from jplephem.spk import SPK
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline, CubicSpline, make_interp_spline
from astropy.utils import iers

from .orbit import field_ppn
from .ranges import C, DAY, epv, header_constants, load, masses, predict, write_rows


SPLIT = "2014-01-01"
BODIES = [10, 2, 399, 301, 4, 5, 6, 7, 8, 9]
RA, DEC = np.deg2rad([286.13, 63.87])
POLE = np.array([np.cos(DEC)*np.cos(RA), np.cos(DEC)*np.sin(RA), np.sin(DEC)])


def point_mass(x, v, positions, velocities, accelerations, potentials, mu, beta):
    """PPN barycentric point-mass acceleration in km/s², with gamma=1."""
    d = x - positions
    r = np.linalg.norm(d, axis=1)
    m3 = mu/r**3
    vi_vj = velocities @ v
    dr_vj = np.sum(d*velocities, axis=1)
    factor = (-2*(beta+1)*sum(mu/r) - (2*beta-1)*potentials + v@v
              + 2*np.sum(velocities**2, axis=1) - 4*vi_vj
              - 1.5*(dr_vj/r)**2 - 0.5*np.sum(d*accelerations, axis=1))
    a = -(m3 * (1+factor/C**2)) @ d
    a += ((m3*(4*(d@v) - 3*dr_vj)) @ (v-velocities)
          + 3.5*(mu/r) @ accelerations) / C**2
    gradient = 3*d.T @ ((m3/r**2)[:, None]*d) - sum(m3)*np.eye(3)
    return a, gradient


class Forcing:
    def __init__(self, kernel, start, end, spacing, asteroid_kernel):
        gm = masses(kernel.stem)
        self.mu = np.array([gm[i] for i in BODIES])
        days = np.arange(start-1, end+2, spacing)
        with SPK.open(kernel) as ep:
            data = [epv(ep, body, 2451545., days, True) for body in BODIES]
            pos, vel = np.array(data).transpose(1, 3, 0, 2)
            mercury = epv(ep, 1, 2451545., days).T
            self.initial = epv(ep, 1, 2451545., start, True).reshape(6)
            # Subtract a smooth numerical reference to resolve metre differences on
            # a 60-million-km orbit. Its second derivative cancels in the full ODE.
            ref_days = np.arange(start-12, end+14, 2.)
            self.reference = make_interp_spline(ref_days, epv(ep, 1, 2451545., ref_days).T, k=7)
        self.trajectory = CubicHermiteSpline(days, pos, vel)
        # Newtonian source accelerations suffice inside the 1/c² corrections.
        source_a, potential = [], []
        for i in range(len(BODIES)):
            others = np.arange(len(BODIES)) != i
            d = pos[:, others] - pos[:, i:i+1]
            r = np.linalg.norm(d, axis=2)
            dm = mercury - pos[:, i]
            rm = np.linalg.norm(dm, axis=1)
            source_a.append(np.sum((self.mu[others]/r**3)[:, :, None]*d, axis=1)
                            + gm[1]*dm/rm[:, None]**3)
            potential.append(np.sum(self.mu[others]/r, axis=1) + gm[1]/rm)
        self.acc = CubicSpline(days, np.array(source_a).transpose(1, 0, 2))
        self.potential = CubicSpline(days, np.array(potential).T)
        self.asteroids = None
        if asteroid_kernel:
            dates = np.arange(start-4, end+8, 8*spacing)
            fields = header_constants("de430")
            with SPK.open(asteroid_kernel) as ep:
                weights, states = [], []
                for seg in ep.segments:
                    assert seg.center == 10 and seg.frame == 1
                    weights.append(fields[f"MA{seg.target-2000000:04d}"])
                    states.append(seg.compute_and_differentiate(2451545., dates))
            assert len(weights) == 343
            self.asteroid_mu = np.array(weights)*fields["AU"]**3/DAY**2
            pos, vel = np.array(states).transpose(1, 3, 0, 2)
            self.asteroids = CubicHermiteSpline(dates, pos, vel)

    def rhs(self, t, state, beta, j2):
        x = self.reference(t) + state[:3]
        v = (self.reference(t, 1) + state[3:6])/DAY
        positions, velocities = self.trajectory(t), self.trajectory(t, 1)/DAY
        a, gradient = point_mass(x, v, positions, velocities, self.acc(t), self.potential(t), self.mu, beta)
        radial = x-positions[0]
        r = np.linalg.norm(radial)
        n = radial/r
        z = n @ POLE
        if self.asteroids is not None:
            da = self.asteroids(t)-radial
            a += (self.asteroid_mu/np.linalg.norm(da, axis=1)**3) @ da
        a += 1.5*j2*self.mu[0]*695700**2/r**4 * ((5*z*z-1)*n - 2*z*POLE)
        # Helioseismic solar spin; components in km and seconds.
        relv = v-velocities[0]
        a += 2*(6.67430e-20*1.90e41/1e6)/(C**2*r**3) * np.cross(relv, POLE-3*z*n)
        deriv = np.empty_like(state)
        deriv[:3], deriv[3:6] = state[3:6], a*DAY**2 - self.reference(t, 2)
        if len(state) > 6:
            variations = state[6:].reshape(6, 6)
            deriv[6:24] = variations[3:].ravel()
            deriv[24:] = (DAY**2*gradient @ variations[:3]).ravel()
        return deriv


def integrate(forcing, start, dates, state, beta, j2, max_step, dense=False):
    local = state.copy()
    local[:3] -= forcing.reference(start)
    local[3:6] -= forcing.reference(start, 1)
    sol = solve_ivp(forcing.rhs, (start, max(dates)), local, t_eval=dates,
                    method="DOP853", args=(beta, j2), max_step=max_step,
                    rtol=2e-12, atol=2e-10, dense_output=dense)
    if not sol.success:
        raise ArithmeticError(sol.message)
    def restore(t, relative):
        state = relative.copy()
        state[:3] += forcing.reference(t).T
        state[3:6] += forcing.reference(t, 1).T
        return state
    if dense:
        return lambda t: restore(t, sol.sol(t))
    return restore(dates, sol.y).T


def stats(r):
    return {"n": len(r), "mean_m": float(np.mean(r)), "rms_m": float(np.sqrt(np.mean(r*r))),
            "median_m": float(np.median(r)), "max_abs_m": float(max(abs(r)))}


def fit(forcing, start, dates, baseline_xyz, baseline_res, los, train, beta, j2, step, kernel, data):
    state = np.r_[forcing.initial, np.eye(6).ravel()]
    nominal = integrate(forcing, start, dates, state, beta, j2, step)
    design = 1000*np.einsum("ni,nij->nj", los, nominal[:, 6:].reshape(-1, 6, 6)[:, :3])
    design = np.column_stack((design, np.ones(len(dates))))
    # Refine the nonlinear orbit after each initial-state correction. The Newtonian
    # variational matrix is used only to choose the next correction.
    parameters = np.zeros(7)
    xyz = nominal[:, :3]
    def residual(pos):
        return baseline_res + 1000*np.sum((pos-baseline_xyz)*los, axis=1) + parameters[6]
    raw = residual(xyz)
    for _ in range(3):
        delta, _, rank, _ = np.linalg.lstsq(design[train], -residual(xyz)[train], rcond=None)
        if rank != 7:
            raise ArithmeticError("The training observations do not identify the initial state and offset.")
        if np.max(abs(design @ delta)) < 0.015:
            break
        parameters += delta
        xyz = integrate(forcing, start, dates, forcing.initial+parameters[:6], beta, j2, step)[:, :3]
    solution = integrate(forcing, start, [np.ceil(max(dates))+1], forcing.initial+parameters[:6],
                         beta, j2, step, dense=True)
    def target(jd1, jd2, velocity=False):
        state = solution((jd1-2451545.)+jd2)
        return (state[:3], state[3:]) if velocity else state[:3]
    with SPK.open(kernel) as ep:
        final, _, _ = predict(ep, data, masses(kernel.stem), target)
    exact_range = (final-data.observed)*C*500 + parameters[6]
    return exact_range, dict(initial_offset_km_km_per_day=parameters[:6].tolist(),
                             range_offset_m=parameters[6], no_fit_test=stats(raw[~train]),
                             max_full_vs_tangent_m=float(max(abs(exact_range-residual(xyz))))), final + parameters[6]/(C*500)


def slope_error(s, r, groups, parameters=8):
    """Cluster sandwich SE for a slope after profiling the other fitted parameters."""
    clusters = np.unique(groups)
    sums = np.array([s[groups == g] @ r[groups == g] for g in clusters])
    correction = len(clusters)/(len(clusters)-1) * (len(r)-1)/(len(r)-parameters)
    return float(np.sqrt(correction*(sums @ sums))/(s @ s))


def run(kernels, source, out, spacing, step, j2, background, asteroids, profile_beta,
        extra_models=None):
    with (source / "light_time.csv").open() as f:
        rows = list(csv.DictReader(f))
    iers.conf.auto_download = False
    data = load()
    assert data.labels == [r["utc"] for r in rows]
    dates = np.array([float(r[background+"_bounce_tdb_days_j2000"]) for r in rows])
    start = np.floor(min(dates))
    train = np.array([r["utc"] < SPLIT for r in rows])
    los = np.array([[float(r[background+"_los_"+k]) for k in "xyz"] for r in rows])
    kernel = kernels / (background+".bsp")
    with SPK.open(kernel) as ep:
        base = epv(ep, 1, 2451545., dates).T
    base_res = np.array([float(r[background+"_minus_observed_m"]) for r in rows])
    asteroid_kernel = kernels / "asteroids.bsp" if asteroids and background == "de430" else None
    forcing = Forcing(kernel, start, np.ceil(max(dates))+1, spacing, asteroid_kernel)
    beta, gamma = field_ppn()
    assert gamma == 1
    models = {"hajduch": float(beta), "gr": 1., "linear_clock": 1.5}
    if extra_models:
        models.update(extra_models)
    cache, result, predicted = {}, {}, {}
    def at(coefficient):
        if coefficient not in cache:
            cache[coefficient] = fit(forcing, start, dates, base, base_res, los, train,
                                     coefficient, j2, step, kernel, data)
        return cache[coefficient]
    summary = dict(background=background, split_utc=SPLIT, start_tdb_days_j2000=start, solar_J2=j2,
                   forcing_spacing_days=spacing, integration_step_limit_days=step,
                   asteroid_count=343 if asteroid_kernel else 0)
    for name in ("de421", "de430", "de440s"):
        r = np.array([float(row[name+"_minus_observed_m"]) for row in rows])
        summary[name] = dict(train=stats(r[train]), test=stats(r[~train]), all=stats(r))
    for name, coefficient in models.items():
        r, calibration, predicted[name] = at(coefficient)
        result[name] = r
        summary[name] = dict(train=stats(r[train]), test=stats(r[~train]), **calibration)
    if profile_beta:
        delta = 0.001
        tangent = (at(1+delta)[0] - at(1-delta)[0])/(2*delta)
        s = tangent[train]
        shift = -(s @ result["gr"][train])/(s @ s)
        best, calibration, predicted["fitted_beta"] = at(1+shift)
        result["fitted_beta"] = best
        months = np.array([12*int(t[:4])+int(t[5:7])-1 for t in data.labels])[train]
        summary["fitted_beta"] = dict(beta_minus_one=float(shift), finite_difference_step=delta,
            month_cluster_se=slope_error(s, best[train], months),
            quarter_cluster_se=slope_error(s, best[train], months//3),
            max_tangent_error_m=float(max(abs(best-result["gr"]-shift*tangent))),
            train=stats(best[train]), test=stats(best[~train]), **calibration)
    for i, row in enumerate(rows):
        row["split"] = "fit" if train[i] else "forecast"
        for name, r in result.items():
            row[name+"_minus_observed_m"] = f"{r[i]:.6f}"
            row[name+"_roundtrip_s"] = f"{predicted[name][i]:.12f}"
        row["hajduch_minus_gr_m"] = f"{result['hajduch'][i]-result['gr'][i]:.6f}"
    write_rows(out / "ranges.csv", rows)
    (out / "summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    for name in (*models, "de421", "de430", "de440s"):
        print(name, "forecast", summary[name]["test"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kernels", type=Path, required=True)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--spacing", type=float, default=0.25)
    parser.add_argument("--step", type=float, default=0.75)
    parser.add_argument("--j2", type=float, default=2.18e-7)
    parser.add_argument("--background", choices=("de421", "de430"), default="de430")
    parser.add_argument("--omit-asteroids", action="store_true")
    parser.add_argument("--profile-beta", action="store_true")
    args = parser.parse_args()
    run(args.kernels, args.input, args.out, args.spacing, args.step, args.j2,
        args.background, not args.omit_asteroids, args.profile_beta)
