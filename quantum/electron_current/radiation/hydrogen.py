"""Transverse 2p--1s current, longitudinal n=2 matrix elements and measured total widths."""

import csv
from fractions import Fraction as F
from math import cos, exp, expm1, sin
from pathlib import Path

from foundations.finite_math.relative_infinity_exponential import exp_interval
from gravity.quantum_exchange.hydrogen_source import atom, records
from gravity.spherical_collapse.exterior.interval import I
from gravity.static_fields.finite_gravity import rational

B = atom.MP_OVER_ME / (1 + atom.MP_OVER_ME)
A = 1 - B
MU = atom.reduced_mass(atom.MP_OVER_ME)
BOHR = atom.HBAR / (MU * atom.C * atom.ALPHA)
GAP = F(3, 8) * MU * atom.C**2 * atom.ALPHA**2
OPTICAL_K = F(3, 8) * atom.ALPHA
NUCLEAR_MASS_RATIOS = {1: atom.MP_OVER_ME, 2: F("7294.29954171")}


def point_dipole_lifetime(z, form="current"):
    """Unrecoiled 2p lifetime in ns for the specified Coulomb two-charge dipole."""
    ratio = NUCLEAR_MASS_RATIOS[z]
    b = ratio / (1 + ratio)
    scaling = MU / (atom.reduced_mass(ratio) * z**4)
    return atom.lifetime_ns((2, 1), form) * scaling / (b + z * (1 - b))**2


def transverse(ka):
    """Normalized transverse electron current. Momentum is in inverse relative Bohr radii."""
    k = rational(ka)
    return 1 / (1 + (2 * k / 3) ** 2) ** 2


def neutral_current(ka):
    k = rational(ka)
    return B * transverse(B * k) + A * transverse(A * k)


def density_squares(ka):
    """Fixed-proton first-Born charge matrix elements, summed over the three 2p substates."""
    k = rational(ka)
    s = k * k
    den = (F(9, 4) + s) ** 6
    return 32 * s * s / den, 72 * s / den


def column_staggered(decay_times_spacing):
    """Enclose the signed alternating sum of cell-integrated, nucleus-on-column current."""
    y = rational(decay_times_spacing)
    if y <= 0:
        raise ValueError("Use a positive atomic width and spacing.")
    # Reduce the exponent before enclosing exp(-y/2), then square outwards to restore it.
    exponent = -y / 2
    halvings = 0
    while exponent < -1:
        exponent /= 2
        halvings += 1
    _, lo, hi = exp_interval(exponent, F(1, 10**33))
    z = I(lo, hi)
    for _ in range(halvings):
        z = z * z
    d = 1 + z * z
    tanh = (1 - z * z) / d
    value = 1 - 2 * z / d * (1 + y * tanh / 4)
    return I(max(0, value.low), min(1, value.high))


def atomic_staggered(h_over_a):
    y = F(3, 2) * rational(h_over_a)
    return B * column_staggered(y / B) + A * column_staggered(y / A)


def sampled_current(spacing, q):
    """Fourier transform of both site-centred, cell-integrated charge currents at arbitrary q."""
    y = 1.5 * float(rational(spacing))
    if y <= 0:
        raise ValueError("Spacing must be positive.")
    if q == 0:
        return 1.0
    phase = complex(cos(q), sin(q))

    def profile(decay):
        half = exp(-decay / 2)
        z = half * half
        complement = -expm1(-decay)
        centre = -expm1(-decay / 2) - half * decay / 4
        denominator = complex(complement + 2 * z * sin(q / 2) ** 2, -z * sin(q))
        ratio = phase / denominator
        # Sum the geometric tail and its first moment over all positive columns.
        tail = ratio * (complement * (2 + decay / 2) - z * decay) + (
            decay * ratio
        ) * z * (complement * ratio)
        return centre + half * tail.real / 2

    return float(B) * profile(y / float(B)) + float(A) * profile(y / float(A))


def width_records(helium=False):
    species = "He+" if helium else "H"
    z = 2 if helium else 1
    ratio = NUCLEAR_MASS_RATIOS[z]
    b = ratio / (1 + ratio)
    d = 1 - b
    ka = z * OPTICAL_K
    scaling = MU / (atom.reduced_mass(ratio) * z**4)
    vertex = b * transverse(b * ka) + z * d * transverse(d * ka)
    ordinary = atom.lifetime_ns((2, 1), "current") * scaling / vertex**2
    length = point_dipole_lifetime(z, "length")
    measured = (
        []
        if helium
        else [
            (r.campaign, r.observed, r.error, "https://doi.org/" + r.doi)
            for r in records.read_lifetimes()
            if r.level == (2, 1)
        ]
    )
    with (Path(__file__).parent / "data/quench.csv").open(newline="") as fp:
        measured.extend(
            (r["campaign"], F(r["lifetime_ns"]), F(r["quoted_ns"]), r["source"])
            for r in csv.DictReader(fp)
            if r["species"] == species
        )
    for campaign, observed, error, source in measured:
        yield {
            "species": species,
            "campaign": campaign,
            "source": source,
            "observed_ns": observed,
            "quoted_ns": error,
            "ordinary_ns": ordinary,
            "length_ns": length,
            "doubled_ns": ordinary / 2,
            "upper_two_errors": ordinary / (observed - 2 * error) - 1,
        }
