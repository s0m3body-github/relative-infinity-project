"""Check finite clock-state transport and propagate published rubidium summaries."""

import argparse
import csv
from fractions import Fraction as F
from pathlib import Path

from gravity.static_fields.compare_static_gravity import root_bounds
from quantum.electron_current.field_analysis import outward, write

HERE = Path(__file__).resolve().parent


def read_table(name):
    with (HERE / (name + ".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def check_edge(f0, f1, ground0, ground1, gap0, gap1):
    e0, e1 = ground0 + gap0, ground1 + gap1
    ground_work = f1 * ground1 - f0 * ground0
    upper_work = f1 * e1 - f0 * e0
    assert upper_work - ground_work == f1 * gap1 - f0 * gap0
    ground_ratio, upper_ratio = f1 * ground1 / (f0 * ground0), f1 * e1 / (f0 * e0)
    gap_ratio = f1 * gap1 / (f0 * gap0)
    assert upper_ratio - ground_ratio == gap0 / e0 * (gap_ratio - ground_ratio)
    assert (upper_ratio == ground_ratio) == (gap1 / gap0 == ground1 / ground0)
    return ground_work, upper_work


def verify_rules():
    # In the m_F=0 spin subspace the exchange matrix has diagonal -1/4
    # and off-diagonal 1 in units of hbar^2. Verify its two level energies.
    for parity, eigenvalue in [(-1, F(-5, 4)), (1, F(3, 4))]:
        assert (F(-1, 4) + parity, 1 - F(parity, 4)) == (
            eigenvalue,
            parity * eigenvalue,
        )
    # Rational identities on equal-scaling and unequal-scaling branches,
    # including a change of the common ground energy and reversed transport.
    nodes = [
        (F(7, 8), F(12), F(1, 3)),
        (F(9, 10), F(15), F(5, 12)),
        (F(10, 11), F(14), F(3, 7)),
    ]

    def edge(left, right):
        f0, ground0, gap0 = left
        f1, ground1, gap1 = right
        return check_edge(f0, f1, ground0, ground1, gap0, gap1)

    first, second, total = (
        edge(nodes[0], nodes[1]),
        edge(nodes[1], nodes[2]),
        edge(nodes[0], nodes[2]),
    )
    assert tuple(a + b for a, b in zip(first, second)) == total
    assert edge(nodes[2], nodes[0]) == tuple(-a for a in total)


def contrast(eta, r):
    return -2 * eta / (r * (2 + eta))


def eta_from_contrast(b, r):
    return -2 * r * b / (2 + r * b)


def run(output):
    verify_rules()
    output.mkdir(parents=True, exist_ok=True)
    result = []

    def record(name, low, high, digits=30):
        result.append([name, *outward(low, high, digits)])

    cal = {s["quantity"]: s for s in read_table("calibrations")}
    nu, recoil, c = (F(cal[key]["value"]) for key in ("nu", "h_over_m", "c"))
    dn = nu * F(cal["nu"]["uncertainty"])
    dr = F(cal["h_over_m"]["uncertainty"])
    scale = nu * recoil / c**2
    raw_min = (nu - dn) * (recoil - dr) / c**2
    # Include either ground- or upper-level recoil-mass convention.
    rmin, rmax = raw_min / (1 + raw_min), (nu + dn) * (recoil + dr) / c**2
    record("excitation_fraction_calibration_box", rmin, rmax)

    fall = read_table("fall_budget")
    values = [F(row["eta_units_1e-10"]) for row in fall]
    errors = [F(row["uncertainty_units_1e-10"]) for row in fall]
    assert values[0] - sum(values[1:-1]) == values[-1]
    low, high = root_bounds(sum(s * s for s in errors[:-1]), 10**16)
    assert round(low, 1) == round(high, 1) == errors[-1]
    record("reconstructed_sigma_units_1e-10", low, high, 12)
    y, sy = values[-1] * F("1e-10"), errors[-1] * F("1e-10")
    z = F("1.96")
    elo, ehi = y - z * sy, y + z * sy
    record("eta_measured_95", elo, ehi)
    candidates = [contrast(v, r) for v in (elo, ehi) for r in (rmin, rmax)]
    record("B_from_fall_95", min(candidates), max(candidates), 6)
    assert eta_from_contrast(contrast(y, scale), scale) == y
    gps = read_table("gps_clocks")
    combined = gps[-1]
    assert combined["clock"] == "Combined"
    assert sum(int(row["clock_days"]) for row in gps[:-1]) == int(
        combined["clock_days"]
    )
    a, sa = (
        F(combined[key]) * F("0.001")
        for key in ("alpha_units_1e-3", "total_sigma_units_1e-3")
    )
    record("gps_alpha_nominal_95", a - z * sa, a + z * sa)
    limit = abs(a) + z * sa
    for name, factor in [
        ("published_static_convention", 1),
        ("leading_kepler_conversion", 2),
    ]:
        b = factor * limit
        max_eta = eta_from_contrast(-b, rmax)
        record(name + "_absolute_eta_scale", 0, max_eta)
    record("one_sigma_fall_over_unit_contrast_scale", sy / rmax, sy / rmin, 4)
    write(output, "results", "quantity low high", result)
    for row in result:
        print(*row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE)
    run(parser.parse_args().output)
