"""Homogeneous electron rest energy exchanged with a massless canonical scalar."""

import json
from dataclasses import dataclass
from math import exp, expm1, log, log1p
from typing import NamedTuple

from gravity.material_universality.charged_binding.constants import ELECTRON_U

from ..records import HERE
from ..reservoir import electron_content

TCMB = 2.7255
INITIAL_TEMPERATURE = 1e7
ABSORBER_Z = 0.88582


@dataclass(frozen=True)
class Background:
    hubble: float = 73.50
    matter: float = 0.2975
    omega_b: float = json.loads((HERE / "wmap9.json").read_text())["mean"][2]
    helium: float = 0.2453

    @property
    def radiation(self):
        return (
            2.472979281e-5
            * (1 + 3.046 * 7 / 8 * (4 / 11) ** (4 / 3))
            / (self.hubble / 100) ** 2
        )

    @property
    def electrons(self):
        per_u, _ = electron_content(str(self.helium))
        return self.omega_b / (self.hubble / 100) ** 2 * float(ELECTRON_U * per_u)


class Point(NamedTuple):
    log_a: float
    log_mass: float
    velocity: float  # d(phi / reduced Planck mass) / d ln a
    kinetic: float  # comoving kinetic energy in present rest energies per electron
    work: float  # cumulative pressure work in the same units


def history(beta, model, *, steps=512, temperature=INITIAL_TEMPERATURE):
    """Shoot for measured m_e and H0 today, from a finite, initially quiet plasma."""
    if beta < 0 or temperature <= TCMB or steps < 2:
        raise ValueError(
            "Use a nonnegative coupling, a past preparation and at least two steps."
        )
    initial = log(TCMB / temperature)
    step = -initial / steps
    radiation, matter, electrons = model.radiation, model.matter, model.electrons
    vacuum0 = 1 - radiation - matter
    if not 0 < electrons < matter or vacuum0 < 0:
        raise ValueError(
            "A positive fixed matter density and nonnegative vacuum are required."
        )

    def advance(mass0, vacuum, record=False):
        def rates(n, mass, v):
            a = exp(n)
            e = electrons * exp(mass)
            matter_comoving = matter - electrons + e
            hubble2_comoving = (radiation / a + matter_comoving + vacuum * a**3) / (
                1 - v * v / 6
            )
            kinetic = hubble2_comoving * v * v / (6 * electrons)
            hprime = (
                -(2 * radiation / a + 1.5 * matter_comoving) / hubble2_comoving
                - v * v / 2
            )
            return (
                beta * v,
                -(3 + hprime) * v - 3 * beta * e / hubble2_comoving,
                3 * kinetic,
            )

        mass, v, work = mass0, 0.0, 0.0
        points = []
        for i in range(steps + 1):
            n = initial + i * step
            m1, v1, w1 = rates(n, mass, v)
            if record:
                points.append(Point(n, mass, v, w1 / 3, work))
            if i == steps:
                break
            m2, v2, w2 = rates(n + step / 2, mass + step * m1 / 2, v + step * v1 / 2)
            m3, v3, w3 = rates(n + step / 2, mass + step * m2 / 2, v + step * v2 / 2)
            m4, v4, w4 = rates(n + step, mass + step * m3, v + step * v3)
            mass += step * (m1 + 2 * m2 + 2 * m3 + m4) / 6
            v += step * (v1 + 2 * v2 + 2 * v3 + v4) / 6
            work += step * (w1 + 2 * w2 + 2 * w3 + w4) / 6
        return mass, v, points

    mass0, vacuum = 0.0, vacuum0
    for _ in range(30):
        final_mass, final_v, _ = advance(mass0, vacuum)
        next_vacuum = vacuum0 - final_v**2 / 6
        if abs(final_mass) < 3e-14 and abs(next_vacuum - vacuum) < 3e-14:
            return advance(mass0, vacuum, record=True)[2]
        mass0 -= final_mass
        vacuum = next_vacuum
    raise ArithmeticError(
        "The present mass and expansion boundary conditions failed to converge."
    )


def at_redshift(points, z, beta):
    n = -log1p(z)
    if not points[0].log_a <= n <= points[-1].log_a + 1e-14:
        raise ValueError("The requested reading lies outside the prepared interval.")
    spacing = (points[-1].log_a - points[0].log_a) / (len(points) - 1)
    i = max(0, min(len(points) - 2, int((n - points[0].log_a) / spacing)))
    left, right = points[i : i + 2]
    f = (n - left.log_a) / spacing

    def hermite(a, b, da, db):
        return (
            a
            + f * spacing * da
            + f * f * ((3 - 2 * f) * (b - a) - spacing * ((2 - f) * da + (1 - f) * db))
        )

    dl, dr = beta * left.velocity, beta * right.velocity
    mass = hermite(left.log_mass, right.log_mass, dl, dr)
    kl = -3 * left.kinetic - exp(left.log_mass) * dl
    kr = -3 * right.kinetic - exp(right.log_mass) * dr
    kinetic = hermite(left.kinetic, right.kinetic, kl, kr)
    work = hermite(left.work, right.work, 3 * left.kinetic, 3 * right.kinetic)
    return Point(
        n, mass, left.velocity + f * (right.velocity - left.velocity), kinetic, work
    )


def ledger_error(points):
    """Largest electron-plus-field-plus-work imbalance, relative to initial m_e,0."""
    start = points[0].log_mass
    return max(
        abs(exp(start) * expm1(p.log_mass - start) + p.kinetic + p.work) for p in points
    )
