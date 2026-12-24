"""Nominal common physical inputs. SI units, z upward from the lower ballistic apex."""

import csv
from dataclasses import dataclass
from functools import lru_cache
from math import pi, sqrt
from pathlib import Path

G = 6.67349e-11  # Tu et al. 2010 torsion balance
G_SIGMA = 0.00018e-11
RADIUS = 0.099895 / 2
HEIGHT = 0.150107
TUNGSTEN_DENSITY = 18263.0
PLATFORM_KG = 34.476
HARDWARE_KG = 7.0  # both stages combined
RECOIL_MASS = 1.44316060e-25
HBAR = 6.62607015e-34 / (2 * pi)
K = 4 * pi / 780.24121e-9


@dataclass(frozen=True)
class Setup:
    close: tuple = (0.040, 0.261)
    far: tuple = (-0.074, 0.377)
    cloud_separation: float = 0.328
    pulse_spacing: float = 0.160
    apex_delay: float = 0.006  # apex after middle pulse
    earth_g: float = 9.80492
    hardware_radius: float = 0.30
    hardware_above_platform: float = (
        0.0  # proxy for the unreported mass-weighted height
    )
    center_mass_shift_kg: float = (
        0.0  # move this mass from a uniform cylinder to its center
    )
    apex_offset: float = 0.0
    cylinder_circle_scale: float = 1.0
    half_middle_gap: float = 0.0  # instantaneous pulses for the nominal comparison


NOMINAL = Setup()


@lru_cache(maxsize=1)
def rings():
    """Seven coaxial annuli per platform. Normalize to the independently weighed mass."""
    with Path(__file__).with_name("platform.csv").open() as f:
        data = list(csv.DictReader(f))
    pieces = []
    for row in data:
        ri, ro, h, offset = (
            float(row[name]) / 1000
            for name in ("inner_mm", "outer_mm", "height_mm", "center_above_top_mm")
        )
        pieces.append((ri, ro, h, offset, float(row["density_kg_m3"])))
    mass = sum(pi * (ro**2 - ri**2) * h * rho for ri, ro, h, _, rho in pieces)
    return tuple(
        (ri, ro, h, offset, rho * PLATFORM_KG / mass)
        for ri, ro, h, offset, rho in pieces
    )


@lru_cache(maxsize=64)
def gauss4(left, right, panels):
    """Composite four-node Gauss-Legendre sum, exact for polynomials of degree ≤7."""
    if type(panels) is not int or panels < 1 or right <= left:
        raise ValueError("Require positive panel count and increasing endpoints")
    dx = (right - left) / panels
    small, big = (sqrt((3 + s * 2 * sqrt(6 / 5)) / 7) for s in (-1, 1))
    wa, wb = (18 + sqrt(30)) / 36, (18 - sqrt(30)) / 36
    return tuple(
        (left + (i + (1 + x) / 2) * dx, w * dx / 2)
        for i in range(panels)
        for x, w in ((-big, wb), (-small, wa), (small, wa), (big, wb))
    )


def times(setup, panels):
    t, gap = setup.pulse_spacing, setup.half_middle_gap
    return gauss4(0, t - gap, panels) + gauss4(t + gap, 2 * t, panels)


def prefix_times(setup, panels):
    """Keep uniformly timed physical reads while excluding the central pulse from the integral."""
    t, gap = setup.pulse_spacing, setup.half_middle_gap
    if type(panels) is not int or panels < 1 or not 0 <= gap < t:
        raise ValueError(
            "Require positive panels and a central half-gap smaller than the pulse spacing."
        )
    if not gap:
        return times(setup, panels)
    rule = gauss4(0.0, 1.0, 1)
    nodes = []
    step = t / panels
    for i in range(2 * panels):
        l, r = i * step, (i + 1) * step
        if i < panels:
            r = max(l, min(r, t - gap))
        else:
            l = min(r, max(l, t + gap))
        nodes.extend((l + (r - l) * x, (r - l) * w) for x, w in rule)
    return tuple(nodes)
