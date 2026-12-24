"""Finite certificates for a shared clock update in microwave and optical beat measurements."""

import argparse
import csv
from fractions import Fraction as F
from pathlib import Path

from quantum.electron_current.field_analysis import decimal, outward, write
from gravity.static_fields.finite_gravity import rational
from gravity.field_equations.hajduch import pi_bounds
from quantum.electron_current.hajduch_electron_current import mul, phase

CLOCKS = Path(__file__).resolve().parents[1]
PI = pi_bounds(10**32)


def records(path):
    with (CLOCKS / path).open(newline="") as stream:
        return list(csv.DictReader(stream))


def coefficient_interval(fs, carrier, ratio, u0, gain):
    """Enclose gain times the difference of sinc functions over twice the budget."""
    t = rational(fs) / 10**15
    if t < 0 or 2 * carrier * t >= 1:
        raise ValueError("The nominal phase advance must lie in [0, pi).")
    lo, hi = [(2 * p * carrier * t) ** 2 for p in PI]
    a, b, c = (1 - ratio**2) / 6, (1 - ratio**4) / 120, (1 - ratio**6) / 5040
    scale = gain / (2 * (1 - u0))
    return scale * (a * lo - b * hi**2), scale * (a * hi - b * lo**2 + c * hi**3)


def crossing(upper, carrier, ratio, u0, gain):
    """Bracket a nonnegative coefficient crossing on the full unaliased branch."""
    if upper < 0:
        return None
    if upper == 0:
        return F(0), F(0)
    # The first two nonzero alternating terms give a global lower bound.
    a = (1 - ratio**2) / 6
    local_end = F(1, 10)  # phase in radians
    global_factor = 1 - (1 + ratio**2) * PI[1] ** 2 / 20
    assert gain * a * local_end**2 * global_factor / (2 * (1 - u0)) > upper
    # The differentiated series is positive through local_end.
    assert 1 - (1 + ratio**2) * local_end**2 / 10 > 0
    # Integer zeptoseconds keep bisection finite and resolve the optical crossover.
    left, right = 0, local_end * 10**21 // (2 * PI[1] * carrier)
    assert coefficient_interval(F(right, 10**6), carrier, ratio, u0, gain)[0] > upper
    while right - left > 1:
        mid = (left + right) // 2
        low, high = coefficient_interval(F(mid, 10**6), carrier, ratio, u0, gain)
        if high < upper:
            left = mid
        elif low > upper:
            right = mid
        else:
            raise ArithmeticError("Crossing overlaps a grid point at this certificate precision.")
    return F(left, 10**6), F(right, 10**6)


def finite_modulation_check(r, u0, zmax):
    """Uniform secant sensitivity relative to the quadratic leading result near the measured ceilings."""
    # Over this speed envelope, theta(u)/theta(u0) is between l and h by concavity of atan.
    umax = F("0.0000021")
    l, h = F("0.999997"), F("1.000003")
    assert l * l < (1 - umax) / (1 - u0) and 1 / (1 - u0) < h * h
    # D' = R * (sinc(theta_H)-sinc(theta_S))/(2*(1-u)).
    # Bound each sinc by its constant, quadratic, and quartic terms.
    low = l / h * (1 - u0) * (l * l - r * r * h * h - h**4 * zmax**2 / 20) / (1 - r * r)
    high = (
        h
        / l
        * (1 - u0)
        / (1 - umax)
        * (h * h - r * r * l * l + (r * h) ** 4 * zmax**2 / 20)
        / (1 - r * r)
    )
    assert 1 - F("0.0002") < low <= high < 1 + F("0.0002")
    return low, high


def composition_check():
    # A compatibility check of rational rotations. Values here are algebra examples.
    a, b, q = F(1, 7), F(2, 9), F(5, 6)
    composed = (a + b) / (1 - a * b)
    assert phase(composed) == mul(phase(a), phase(b))
    direct = phase(q * composed)
    from_parts = mul(phase(q * a), phase(q * b))
    assert direct != from_parts
    assert from_parts == phase(q * (a + b) / (1 - q * q * a * b))
    assert mul(phase(q * a), phase(-q * a)) == (1, 0)


def run(output=None):
    values = {r["quantity"]: F(r["value"]) for r in records("phase_updates/inputs.csv")}
    s, h, u0 = values["sapphire"], values["maser"], values["u0"]
    ratio = h / s
    assert 0 < ratio < 1 and 0 <= u0 < 1
    composition_check()
    mod_lo, mod_hi = finite_modulation_check(ratio, u0, F("0.001"))
    print("Near-ceiling secant / leading sensitivity:", *outward(mod_lo, mod_hi, 7))
    rows = []
    for record in records("process_rates/tobar_boost.csv"):
        estimate = F(record["p_kt_in_1e_minus8"])
        sigma = F(record["standard_error_in_1e_minus8"])
        upper = estimate + F("1.96") * sigma
        for convention, gain in [("eq8", F(1)), ("12GHz", s / values["normalization"])]:
            interval = crossing(upper / 10**8, s, ratio, u0, gain)
            endpoints = ["", ""]
            updates = ""
            if interval is not None:
                endpoints = list(outward(*interval, 6))
                updates = str(10**15 // (h * interval[1]))
            rows.append(
                [
                    record["component"],
                    convention,
                    decimal(upper, 3),
                    "empty" if interval is None else "crossing",
                    *endpoints,
                    updates,
                ]
            )
            print(*rows[-1])
    cavity = values["optical_cavity"]
    iodine = values["iodine_harmonic"] * cavity
    # Magnitude projection avoids assigning a sign to the second-harmonic beat readout.
    optical_upper = abs(values["brax_estimate"]) + F("1.96") * values["brax_error"]
    opt_lo, opt_hi = crossing(optical_upper, iodine, cavity / iodine, u0, F(1))
    assert 2 * PI[1] * iodine * opt_hi / 10**15 < F("0.04")
    print(
        "Optical secant / leading sensitivity:",
        *outward(*finite_modulation_check(cavity / iodine, u0, F("0.04")), 7)
    )
    paris_bound = coefficient_interval(opt_hi, s, ratio, u0, F(1))[1]
    transfer = [
        [
            decimal(optical_upper, 8),
            *outward(1000 * opt_lo, 1000 * opt_hi, 3),
            str(10**15 // (h * opt_hi)),
            outward(F(0), paris_bound, 17)[1],
        ]
    ]
    print("Optical endpoint in attoseconds and microwave projection:", *transfer[0])
    if output:
        output.mkdir(parents=True, exist_ok=True)
        write(
            output,
            "optical_transfer",
            "absolute_coefficient_upper crossing_lo_as crossing_hi_as lower_updates_per_maser_cycle paris_coefficient_upper",
            transfer,
        )
        write(
            output,
            "published_limits",
            "component readout positive_endpoint_in_1e_minus8 overlap crossing_lo_fs crossing_hi_fs lower_updates_per_maser_cycle",
            rows,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Write the limits table to this directory.")
    run(parser.parse_args().output)
