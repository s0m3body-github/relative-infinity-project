"""Bound the finite work of transporting a neutral body in the solar impedance law."""

import argparse
import csv
from fractions import Fraction as F
from pathlib import Path

from clocks.solar_potential.hajduch_yb_solar import K, MASS_AU, impedance
from gravity.field_equations.hajduch import static_gr_shell
from gravity.static_fields.compare_static_gravity import cube_root_bounds, root_bounds
from quantum.electron_current.field_analysis import decimal, outward, write

HERE = Path(__file__).resolve().parent
AU_M = 149597870700
SOLAR_ACCEL = MASS_AU * 299792458**2 / AU_M
FEMTO = 10**15


def charge(z, a):
    # Damour--Donoghue Eq. 76, with A*m_amu/m_atom set to unity.
    lo, hi = cube_root_bounds(a, 10**18)
    base = (F("-1.4") + F("8.2") * z / a) / 10**4
    c = F("0.00077") * z * (z - 1) / a
    return base + c / hi, base + c / lo


def edge_gain(u0, u1):
    """Return the ratio of fractional h and f changes with centered denominators."""
    if not 0 < u0 < u1 < 2:
        raise ValueError("Expected an inward exterior edge")
    fs = []
    hs = []
    for u in (u0, u1):
        radius = MASS_AU / u
        _, _, f = static_gr_shell(MASS_AU, radius)
        h = impedance(radius)
        assert h == 4 * f / (1 + f) ** 2
        fs.append(f)
        hs.append(h)
    f0, f1 = fs
    h0, h1 = hs
    slope = 4 * (1 - f0 * f1) / ((1 + f0) ** 2 * (1 + f1) ** 2)
    assert h1 - h0 == slope * (f1 - f0)
    gain = (f0 + f1) / (h0 + h1) * slope
    return gain


def eotvos(be, al, gain):
    # Monotone in the Be charge and decreasing in the Al charge for gain >= 0.
    return (be - al) * gain / (1 + (be + al) * gain / 2)


def mean_and_error(values):
    n = len(values)
    mean = sum(values) / n
    v = sum((s - mean) ** 2 for s in values) / (n * (n - 1))
    return mean, root_bounds(v, 10**12)


def run(output):
    output.mkdir(parents=True, exist_ok=True)
    be, al = charge(4, 9), charge(13, 27)
    write(
        output,
        "material_sensitivities",
        "material Z A Q_low Q_high",
        [
            [name, z, a, *outward(*bounds, 22)]
            for name, z, a, bounds in [("Be", 4, 9, be), ("Al", 13, 27, al)]
        ],
    )
    gain = MASS_AU / 2
    eta_lo = eotvos(be[0], al[1], gain)
    eta_hi = eotvos(be[1], al[0], gain)
    contrast_lo, contrast_hi = be[0] - al[1], be[1] - al[0]
    acc_lo, acc_hi = (
        q * gain * SOLAR_ACCEL * FEMTO for q in (contrast_lo, contrast_hi)
    )
    assert eotvos(be[1], al[0], F(0)) == 0 and eta_hi < 0
    # Verify midpoint division of work with the same affine material law on
    # both ends. The field values are exact, the finite step is a convergence
    # check independent of the experiment's actual pendulum geometry.
    edges = []
    u = MASS_AU
    for part in (10, 100, 1000, 10000):
        d = u / part
        g = edge_gain(u - d, u + d)
        assert abs(g - gain) < 2 * d * d
        edges.append([part, decimal(g, 28), decimal(abs(g - gain), 32)])
        radii = [MASS_AU / (u - d), MASS_AU / (u + d)]
        f0, f1 = [static_gr_shell(MASS_AU, r)[2] for r in radii]
        h0, h1 = map(impedance, radii)
        for q in (be[0], al[1]):
            m0, m1 = [1 + q * (2 * h / (h0 + h1) - 1) for h in (h0, h1)]
            assert f0 * m0 - f1 * m1 == (f0 - f1) * (1 + q * g)
    write(
        output, "finite_edges", "relative_half_width_inverse gain absolute_error", edges
    )
    with (HERE / "two_day_points.csv").open() as f:
        points = list(csv.DictReader(f))
    mea = []
    for name, subset in [
        ("all", points),
        ("ori0", [r for r in points if r["orientation_deg"] == "0"]),
        ("ori180", [r for r in points if r["orientation_deg"] == "180"]),
    ]:
        for component in ("sun", "quadrature"):
            mean, se = mean_and_error([F(r[component + "_fm_s2"]) for r in subset])
            mea.append([name, component, len(subset), decimal(mean), *outward(*se, 12)])
    write(
        output,
        "segment_means",
        "group component n mean_fm_s2 se_low_fm_s2 se_high_fm_s2",
        mea,
    )
    reported_eta = F("2.1e-13")
    gaussian_edge = F(".66") + F("1.96") * F(".61")
    rows = [
        ["GR", "eta", 0, 0],
        ["common_rate_universal_mass", "eta", 0, 0],
        ["solar_alpha_bulk", "eta", *outward(eta_lo, eta_hi, 26)],
        ["solar_alpha_bulk", "fm_s2", *outward(acc_lo, acc_hi, 10)],
        [
            "prediction_over_reported_limit",
            "ratio",
            *outward(abs(eta_hi) / reported_eta, abs(eta_lo) / reported_eta, 8),
        ],
        [
            "prediction_over_conservative_95_edge",
            "ratio",
            *outward(abs(acc_hi) / gaussian_edge, abs(acc_lo) / gaussian_edge, 8),
        ],
    ]
    # For a slowly varying solar slope, eta is |delta Q| times the slope
    # at leading weak-field order. Display the two bound conventions separately.
    for name, limit in [
        ("reported", reported_eta),
        ("conservative", gaussian_edge / (SOLAR_ACCEL * FEMTO)),
    ]:
        low, high = limit / abs(contrast_lo), limit / abs(contrast_hi)
        rows.append([name + "_alpha_slope_limit", "per_u", *outward(low, high, 20)])
        orbit_scale = abs(K) * F("1.65e-10")
        rows.append(
            [
                name + "_clock_semiamplitude_limit",
                "fractional",
                *outward(orbit_scale * low, orbit_scale * high, 29),
            ]
        )
    write(output, "predictions", "quantity unit low high", rows)
    print(
        "Solar Be minus Al:",
        decimal((eta_lo + eta_hi) / 2 * 10**12, 5),
        "x 1e-12;",
        decimal((acc_lo + acc_hi) / 2, 3),
        "fm/s^2",
    )
    print("Recovered published in-phase mean and standard error:", mea[0][3:5])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=HERE)
    run(p.parse_args().output)
