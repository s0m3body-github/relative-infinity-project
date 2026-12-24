"""Hydrostatic interiors and static, quadrupole Love response in G=M=R=1."""

from dataclasses import dataclass
from math import log10, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

GM_SUN = 1.3271244e20
R_SUN = 6.957e8
G_CGS = 6.67430e-8


@dataclass
class Interior:
    mass: float
    radius: float
    fields: object  # x -> dimensionless density, gravity, sound speed squared, Brunt squared

    @property
    def t_dyn(self):
        return sqrt((self.radius * R_SUN) ** 3 / (self.mass * GM_SUN))

    @property
    def log_g(self):
        return log10(100 * GM_SUN * self.mass / (self.radius * R_SUN) ** 2)


def held_curve(x, y):
    """Use constant end values outside the published radial grid."""
    low, high = x[0], x[-1]
    spline = PchipInterpolator(x, y)
    return lambda r: spline(np.clip(r, low, high))


def propagation(path, frequency_dex=0):
    data = np.genfromtxt(path, names=True, delimiter=",", dtype=None, encoding="utf8")
    curves = []
    for name in ("N2", "L1sq", "h1"):
        rows = data[data["series"] == name]
        x, idx = np.unique(rows["r_over_R"], return_inverse=True)
        values = np.array([np.median(rows["value"][idx == i]) for i in range(len(x))])
        if name == "N2":
            values = values / x**2 * 10**frequency_dex
        if name == "L1sq":
            values = values * x**2 / 2 * 10**-frequency_dex
        curves.append(held_curve(x, values))
    return curves


def corsico(path, hydrogen=0.0145, frequency_dex=0, step=0.007, track_logg=6.227):
    n, sound, composition = propagation(path, frequency_dex)
    start = 1e-6

    def atmosphere(central, dense=False):
        def field(r, state):
            u, log_density, _ = state
            gravity = u / r**2
            mass_prime = r * r * np.exp(log_density)
            return (
                mass_prime,
                -gravity / sound(r) - r * r * n(r) / gravity,
                mass_prime * composition(r),
            )

        return solve_ivp(
            field,
            (start, 1),
            (central * start**3 / 3, np.log(central), 0.0),
            method="DOP853",
            rtol=2e-7,
            atol=(1.0e-19, 2.0e-8, 1.0e-14),
            max_step=step,
            dense_output=dense,
        )

    def cut(central):
        sol = atmosphere(central)
        if not sol.success:
            raise ArithmeticError(sol.message)
        return sol.y[2, -1] / sol.y[0, -1] - hydrogen

    alternatives = []
    for a, b in ((0.009, 0.028), (0.054, 0.22)):
        central = brentq(cut, a, b, xtol=5e-8)
        sol = atmosphere(central, True)
        u_surface = sol.y[0, -1]
        radius = (GM_SUN * 0.1762 / u_surface) ** (1 / 3) / R_SUN

        def fields(x, sol=sol, scale=u_surface):
            u, log_density, _ = sol.sol(np.maximum(x, start))
            return (
                np.exp(log_density) / (4 * pi * scale),
                u / (x * x * scale),
                sound(x) / scale,
                x * x * n(x) / scale,
            )

        star = Interior(0.1762, radius, fields)
        alternatives.append(
            (
                star,
                dict(
                    radius_solar=radius,
                    log_g=star.log_g,
                    central_4piG_rho_s2=central,
                    hydrogen_fraction=sol.y[2, -1] / u_surface,
                ),
            )
        )
    chosen = min(alternatives, key=lambda a: abs(a[0].log_g - track_logg))
    return chosen[0], [a[1] for a in alternatives]


def mesa(path):
    raw = np.genfromtxt(path, names=True, delimiter=",")
    m, r = raw["mass_solar"], raw["face_radius_solar"]
    radius, mass = r[-1], m[-1]
    x = r / radius
    centers = ((x**3 + np.r_[0, x[:-1]] ** 3) / 2) ** (1 / 3)
    physical = Interior(mass, radius, None)
    # MESA density and sound speed are zone averages. The supplied masses are face values.
    shell_volume = 4 * pi / 3 * np.diff(np.r_[0, x**3])
    raw_density = 10 ** raw["log_density_cgs"] * G_CGS * physical.t_dyn**2
    # Calibrate the density unit to the mass and radius in the same MESA file.
    # This removes the small difference between solar-unit conventions.
    density = held_curve(centers, np.log(raw_density / (shell_volume @ raw_density)))
    derivative = PchipInterpolator(
        centers, np.log(10) * raw["log_density_cgs"]
    ).derivative()
    sound = held_curve(
        centers,
        np.log((0.01 * raw["sound_cm_s"] * physical.t_dyn / (R_SUN * radius)) ** 2),
    )
    enclosed_over_x3 = held_curve(x, (m / mass) / x**3)

    def fields(at):
        rho = np.exp(density(at))
        g = at * enclosed_over_x3(at)
        c2 = np.exp(sound(at))
        # Mark convective layers as neutral in the conservative standing-mode control.
        n2 = -g * (derivative(np.clip(at, centers[0], centers[-1])) + g / c2)
        return rho, g, c2, n2

    physical.fields = fields
    return physical


def statics(star):
    def flow(r, state):
        eta, _, _ = state
        rho, g, _, _ = star.fields(r)
        ratio = 4 * pi * r * rho / (3 * g)
        return (
            (6 - eta * (eta - 1) - 6 * ratio * (1 + eta)) / r,
            8 * pi * r**4 * rho / 3,
            4 * pi * r**2 * rho,
        )

    start = 5e-5
    sol = solve_ivp(
        flow,
        (start, 1),
        (0.0, 0.0, 0.0),
        rtol=3e-8,
        atol=2e-11,
        max_step=0.003,
        method="DOP853",
    )
    if not sol.success:
        raise ArithmeticError(sol.message)
    eta, inertia, integrated_mass = sol.y[:, -1]
    return dict(
        inertia=inertia,
        apsidal=(3 - eta) / (2 * (2 + eta)),
        mass_integral=integrated_mass,
        dynamical_s=star.t_dyn,
        radius_solar=star.radius,
        mass_solar=star.mass,
        log_g=star.log_g,
    )
