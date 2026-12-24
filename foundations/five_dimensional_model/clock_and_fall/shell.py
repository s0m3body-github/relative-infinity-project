"""Counts and release accelerations for a supported thin shell, using a finite outer station."""

import json
from dataclasses import dataclass
from fractions import Fraction as F

from gravity.compact_binary.strong_fall.moving_shell.kick.response import exp
from gravity.compact_binary.strong_fall.moving_shell.study import stored
from gravity.spherical_collapse.exterior.interval import I
from gravity.static_fields.finite_gravity import rational


@dataclass(frozen=True)
class Station:
    rate: I        # Only ratios of stationary rates are observable.
    release: I     # Initial outward acceleration in units of c²/B.
    normal: I      # Outward change of areal radius per unit proper radial length.


def compactness(mass, radius):
    radius = rational(radius)
    if radius <= 0:
        raise ValueError("An exterior station needs a positive areal radius.")
    mass = mass if isinstance(mass, I) else I(mass)
    if mass.low < 0:
        raise ValueError("Use a nonnegative exterior mass length.")
    return mass / radius


def hajduch_exterior(mass, radius):
    """Solve s=x exp(-x) on its increasing-area branch by enclosing x=s exp(x)."""
    s = compactness(mass, radius)
    if (s * exp(I(1))).high >= 1:
        raise ValueError("The input enclosure must lie strictly below the area throat.")
    x = I(0, 1)
    for _ in range(48):
        x = s * exp(x)
        if x.high - x.low <= F(1, 10**21):
            break
    return Station(exp(-x), -x / rational(radius), 1 - x)


def standard_exterior(mass, radius):
    """Static Schwarzschild clock, initial release and circumference slope."""
    s = compactness(mass, radius)
    if 2 * s.high >= 1:
        raise ValueError("A static reference station must be outside the horizon.")
    f = (1 - 2*s).sqrt()
    return Station(f, -s / (rational(radius) * f), f)


def hajduch_transfer(segments):
    """Inner/outer tick ratio from one-sided normal components on each vacuum segment."""
    drop = sum((inner - outer for inner, outer in segments), I(0))
    return exp(drop)


def standard_transfer(segments):
    ratio = I(1)
    for inner, outer in segments:
        ratio = ratio * inner / outer
    return ratio


def readings(exterior, transfer, mass, shell_radius, probe_radius):
    """B=1. Compare centre and outer clocks, then release a probe from rest."""
    shell_radius, probe_radius = map(rational, (shell_radius, probe_radius))
    if not (0 < shell_radius < 1 and 0 <= probe_radius <= 1):
        raise ValueError("Place the shell and probe within the finite outer station.")
    if probe_radius == shell_radius:
        raise ValueError("Specify a side of the material surface for a release.")
    outer = exterior(mass, 1)
    surface = exterior(mass, shell_radius)
    centre = Station(surface.rate, I(0), I(1))
    probe = centre if probe_radius < shell_radius else exterior(mass, probe_radius)
    segments = ((centre.normal, centre.normal), (surface.normal, outer.normal))
    count = transfer(segments)
    if not count.overlaps(centre.rate / outer.rate):
        raise ArithmeticError("The normal transfer and stationary rate comparison disagree.")
    return {
        "exterior_mass_length_over_B": mass,
        "centre_per_outer": count,
        "centre_normal": centre.normal,
        "centre_release": centre.release,
        "outer_release": outer.release,
        "probe_release": probe.release,
    }


def mass_from_material(radius, proper_mass):
    """Use total surface rest energy at a held areal radius on the common weak branch."""
    radius, proper_mass = map(rational, (radius, proper_mass))
    u = compactness(proper_mass, radius)
    if 2 * u.high >= 1:
        raise ValueError("Use the outer Hajduch material branch with Gm/(Rc²) below one half.")
    x = 2*u / (1 + (1 - 2*u).sqrt())
    return radius * x * exp(-x), radius * u * (1 - u/2)


def experiment():
    tight, wide, probe = F(1, 4), F(1, 2), F(3, 8)
    pull = I(F(1, 40))
    matched = (pull * exp(-pull), pull / ((1 + pull*pull).sqrt() + pull))
    proper_mass = F(1, 40)
    inputs = {
        "matched_outer_pull": (matched, matched),
        "fixed_proper_mass": (mass_from_material(tight, proper_mass),
                              mass_from_material(wide, proper_mass)),
    }
    results = {}
    for name, (m_tight, m_wide) in inputs.items():
        result = {}
        laws = (("hajduch", hajduch_exterior, hajduch_transfer),
                ("standard", standard_exterior, standard_transfer))
        for (model, exterior, transfer), a, b in zip(laws, m_tight, m_wide, strict=True):
            small = readings(exterior, transfer, a, tight, probe)
            large = readings(exterior, transfer, b, wide, probe)
            result[model] = {"tight": small, "wide": large,
                             "tight_over_wide": small["centre_per_outer"] / large["centre_per_outer"]}
        results[name] = result
    return results


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2, default=stored))
