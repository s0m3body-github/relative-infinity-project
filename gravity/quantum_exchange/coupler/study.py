"""Exact circuit fixtures. Units are scaled with C = k = 1 and a flux of one.

Run from the project root with python3 -S -m gravity.quantum_exchange.coupler.study.
"""

import json
from fractions import Fraction as F

from gravity.quantum_exchange.source_constraints import chain, product, rank


def mode_step(flux, voltage, omega2, dt):
    """Implicit midpoint for one undamped mode; invert a scalar positive factor."""
    half = F(dt) / 2
    mid_voltage = (voltage - half * omega2 * flux) / (1 + half**2 * omega2)
    return flux + dt * mid_voltage, 2 * mid_voltage - voltage


def pair_step(state, link, dt):
    """One closed step of identical linear nodes with a coupling capacitor."""
    if link < 0 or dt <= 0:
        raise ValueError("Require nonnegative capacitance and positive duration")
    left, right, vl, vr = map(F, state)
    even = mode_step(left + right, vl + vr, 1, dt)
    odd = mode_step(left - right, vl - vr, F(1) / (1 + 2 * link), dt)
    return tuple(
        v for a, b in zip(even, odd, strict=True) for v in ((a + b) / 2, (a - b) / 2)
    )


def energies(state, link):
    left, right, vl, vr = map(F, state)
    return (
        (left**2 + vl**2) * F(1, 2),
        (right**2 + vr**2) * F(1, 2),
        link * (vl - vr) ** 2 * F(1, 2),
    )


def boundary_record(before, after, link):
    """Joules delivered over this interval, in the fixture energy unit."""
    vl = (before[2] + after[2]) * F(1, 2)
    vr = (before[3] + after[3]) * F(1, 2)
    charge = link * ((after[2] - after[3]) - (before[2] - before[3]))
    delta = [
        y - x
        for x, y in zip(energies(before, link), energies(after, link), strict=True)
    ]
    return {
        "node_left": delta[0],
        "node_right": delta[1],
        "capacitor": delta[2],
        "left_terminal_out": vl * charge,
        "right_terminal_in": vr * charge,
        "mid_cut_left_out": (vl + vr) * charge / 2,
        "mid_cut_right_out": -(delta[1] + delta[2] / 2),
    }


def bond_charge(state, link):
    """Conserved extra source in joules for the linear isolated pair."""
    left, right, vl, vr = map(F, state)
    return F(1, 2) * link * ((vl - vr) ** 2 + (left - right) ** 2 / (1 + 2 * link))


def nonlinear_charge_rate(state, link, extra_left_force):
    """Derivative of the harmonic bond charge with an added left potential slope."""
    left, right, vl, vr = map(F, state)
    delta_acceleration = -(left - right + extra_left_force) / (1 + 2 * link)
    return link * (vl - vr) * (delta_acceleration + (left - right) / (1 + 2 * link))


def curvature_dimension(link, curvature_pairs):
    """Solve for R in A=R M symmetric and R Hess(V) symmetric at each point."""
    # Coordinates are R11, R12, R21, R22. Common node capacitances are one.
    rows = [[-link, 1 + link, -(1 + link), link]]
    rows.extend([0, right, -left, 0] for left, right in curvature_pairs)
    return 4 - rank([[F(x) for x in row] for row in rows])


def path_dimension(caps, stiffness, bonds):
    """Count nearest-neighbor D with A=D diag(1/k) M symmetric and local."""
    n = len(caps)
    if (
        n < 2
        or len(bonds) != n - 1
        or len(stiffness) != n
        or min(*caps, *stiffness) <= 0
    ):
        raise ValueError("Require positive node elements and one bond per link")
    diag = list(caps)
    for i, cap in enumerate(bonds):
        if cap < 0:
            raise ValueError("Require nonnegative coupling capacitance")
        diag[i] += cap
        diag[i + 1] += cap
    m = chain(diag, [-x for x in bonds])
    inv_k_m = [[v / k for v in row] for k, row in zip(stiffness, m, strict=True)]
    positions = [(i, j) for i in range(n) for j in range(i, min(i + 2, n))]
    residuals = []
    for i, j in positions:
        d = [[F(0)] * n for _ in range(n)]
        d[i][j] = d[j][i] = 1
        a = product(d, inv_k_m)
        residuals.append(
            [a[p][q] - a[q][p] for p in range(n) for q in range(p + 1, n)]
            + [a[p][q] for p in range(n) for q in range(n) if abs(p - q) > 1]
        )
    return len(positions) - rank(residuals)


def doublet(r):
    """Signed even-minus-odd gaps in units of hbar times the bare frequency."""
    r = F(r)
    if not 0 < r <= 1:
        raise ValueError("Require a frequency ratio in (0,1]")
    s = 1 - r**2
    return {
        "exact_H": 1 - r,
        "exact_H_plus_B": 1 - r - s * r,
        "projected_H": s / 2,
        "projected_H_plus_B": -(s * r**2) / 2,
    }


def phase_bound(r, duration, steps):
    """Absolute beat-phase error in radians; duration in inverse bare frequency."""
    r, duration = F(r), F(duration)
    if not 0 < r <= 1 or duration < 0 or type(steps) is not int or steps < 1:
        raise ValueError(
            "Require a valid frequency ratio, duration and positive step count"
        )
    return F(duration) ** 3 * (1 + r**3) / (12 * steps**2)


def results():
    r = F(19, 20)
    link = (1 / r**2 - 1) / 2
    initial = tuple(F(x) for x in (1, 0, 1, 0))
    final = pair_step(initial, link, F(1, 4))
    h_over_c2 = F("6.62607015e-34") / 299792458**2
    return {
        "frequency_ratio": r,
        "link_to_ground_capacitance": link,
        "initial_state": initial,
        "final_state": final,
        "step_duration": F(1, 4),
        "transfer": boundary_record(initial, final, link),
        "harmonic_B_change": bond_charge(final, link) - bond_charge(initial, link),
        "B_rate_with_quartic_left": nonlinear_charge_rate(initial, link, F(1)),
        "source_dimensions_excluding_offset": {
            "linear_pair": curvature_dimension(link, [(1, 1)]),
            "nonlinear_pair": curvature_dimension(link, [(1, 1), (4, 1)]),
            "connected_three": path_dimension([1, 2, 3], [2, 3, 5], [1, 2]),
            "two_separate_pairs": path_dimension([1] * 4, [1] * 4, [1, 0, 2]),
            "two_joined_pairs": path_dimension([1] * 4, [1] * 4, [1, F(1, 1000), 2]),
        },
        "gap_hbar_omega": doublet(r),
        "projected_full_swap_energy": (1 + r**2) / 2,
        "beat_phase_20_time_units": {
            n: phase_bound(r, 20, n) for n in (64, 128, 256, 512)
        },
        "conditional_mass_kg": h_over_c2 * F("13.259519e6"),
        "calibration_only_se_kg": h_over_c2 * F("0.020960e6"),
    }


if __name__ == "__main__":
    print(json.dumps(results(), default=str, indent=2))
