"""Conditional bound on a physical exchange cadence from the existing 85/87 Rb record."""

import csv
from fractions import Fraction as F

from gravity.material_universality.records import DATA
from gravity.orbits.finite_free_fall import atan_small
from gravity.static_fields.compare_static_gravity import root_bounds
from simulator.local import pi_interval

PLANCK_SI = F("6.62607015e-34")
ATOMIC_MASS_SI = F("1.66053906892e-27")
LIGHT_SI = 299792458


def response(x):
    if not x:
        return F(1), F(1)
    if not 0 < x < F(1, 2):
        raise ValueError("This enclosure uses the weak finite-cadence branch")
    low, high = atan_small(x, 10**55)
    return low / x, high / x


def contrast(tick, masses):
    (a, b), (c, d) = (response(tick * m) for m in masses)
    return 2 * (a - d) / (a + d), 2 * (b - c) / (b + c)


def limit():
    with (DATA / "composition.csv").open() as f:
        atoms = {r["sample"]: r for r in csv.DictReader(f)}
    masses = [F(atoms[k]["atomic_mass_u"]) for k in ("Rb85", "Rb87")]
    with (DATA / "earth_fall.csv").open() as f:
        observation = next(r for r in csv.DictReader(f) if r["pair"] == "Rb85-Rb87")
    _, sigma = root_bounds(
        F(observation["stat"]) ** 2 + F(observation["syst"]) ** 2, 10**20
    )
    upper = (F(observation["eta"]) + F("1.96") * sigma) * F(10) ** int(
        observation["unit_power"]
    )
    low, high = F(0), F(1, 10**4)
    assert contrast(high, masses)[0] > upper
    for _ in range(50):
        mid = (low + high) / 2
        a, b = contrast(mid, masses)
        if b < upper:
            low = mid
        elif a > upper:
            high = mid
        else:
            raise ArithmeticError(
                "Insufficient arctangent precision to isolate this bisection point"
            )
    # SI conversion at the central CODATA 2022 atomic mass unit, separate from the bound in clock units.
    pi_lo, pi_hi = pi_interval(80)
    factor = PLANCK_SI / (2 * ATOMIC_MASS_SI * LIGHT_SI**2)
    seconds = (low * factor / pi_hi, high * factor / pi_lo)
    return {
        "dimensionless_threshold": (low, high),
        "eta_upper": upper,
        "eta_at_low": contrast(low, masses),
        "eta_at_high": contrast(high, masses),
        "cadence_seconds": float(seconds[1]),
        "cadence_interval_s": seconds,
        "length_m": float(seconds[1] * LIGHT_SI),
        "masses_u": masses,
    }
