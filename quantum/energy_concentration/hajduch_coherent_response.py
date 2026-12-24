"""Finite benchmarks for the coherent concentration paper. Standard library only."""
from fractions import Fraction as F
from math import ceil

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational
from gravity.field_equations.hajduch import pi_bounds
from quantum.energy_concentration.hajduch_contraction import trap_comparison


def magnetic_response(gap, mixing, contrast, field_energy, tolerance):
    """Enclose the lower-state spin secant (or weak-field slope at zero)."""
    gap, v, eta, b, tol = map(rational, (gap, mixing, contrast, field_energy, tolerance))
    if gap <= 0 or tol <= 0:
        raise ValueError("Use positive gap and tolerance.")
    if v == 0 and abs(eta*b) >= gap:
        raise ValueError("A bare level crossing prevents the chosen branch identification.")
    scale = max(1, ceil(1/tol))
    while True:
        lower_gap = root_bounds((gap-eta*b)**2+4*v*v, scale)
        upper_gap = root_bounds((gap+eta*b)**2+4*v*v, scale)
        s_low = lower_gap[0]+upper_gap[0]
        s_high = lower_gap[1]+upper_gap[1]
        if s_low > 0:
            endpoints = [1+eta/2-gap*eta/s for s in (s_low, s_high)]
            low, high = sorted(endpoints)
            if high-low <= tol:
                return low, high
        scale *= 2


def pauli_shape(momentum_squared, tolerance):
    """Enclose the on-shell one-loop QED ratio F2(-Q²)/F2(0), t=Q²/m²."""
    t, tol = map(rational, (momentum_squared, tolerance))
    if t < 0 or tol <= 0:
        raise ValueError("Use nonnegative spacelike Q²/m² and positive tolerance.")
    r = t / (4+t)
    j, power, lower = 0, F(1), F(0)
    while True:
        lower += (1-r)*power/(2*j+1)
        power *= r
        tail = power/(2*j+3)
        if tail <= tol:
            return lower, lower+tail, j+1
        j += 1


def phase_fraction_ceiling():
    """Upper bound for a same-sign phase share in a specified once-per-turn loss model."""
    a, da = F("0.00115965218059"), F("0.00000000000013")
    pl, ph = pi_bounds(10**22)
    x_low, x_high = 2*pl*(a-da), 2*ph*(a+da)
    # 1-cos(f*x) >= (f*x)^2 (1/2 - x_high²/24) for 0 <= f <= 1.
    _, _, coherence_loss_ceiling = trap_comparison()
    limit2 = coherence_loss_ceiling / (x_low**2 * (F(1, 2)-x_high**2/24))
    return root_bounds(limit2, 10**18)[1]


if __name__ == "__main__":
    # The lower state (4,-3)/5 at zero field is normalized, with energy -9.
    wide, compact = F(4, 5), F(-3, 5)
    assert wide**2+compact**2 == 1
    assert 12*compact == -9*wide and 12*wide+7*compact == -9*compact
    assert 4*wide**2+compact**2 == F(73, 25)
    for eta in (F(-1), F(0), F(1)):
        expected = 1+eta*compact**2
        assert magnetic_response(7, 12, eta, 0, "1e-12") == (expected, expected)
        lo, hi = magnetic_response(7, 12, eta, F(1, 10), "1e-12")
        field_error = abs(eta)*7*(eta/10)**2/(4*25**3)
        assert lo >= expected-field_error and hi <= expected+field_error
        if eta > 0:
            assert lo > expected
        elif eta < 0:
            assert hi < expected
        assert magnetic_response(7, 12, eta, F(-1, 10), "1e-12") == (lo, hi)
        assert (eta*wide*compact)**2 == (expected-1)*(eta*wide**2)
    assert magnetic_response(1, 0, 2, "0.1", "1e-12") == (1, 1)
    print("Finite radius example: 4 -> 73/25. Weak-field response at eta=0 and 1: 1 and 34/25.")
    ceiling = phase_fraction_ceiling()
    assert F("0.000217") < ceiling < F("0.000219")
    print(f"Conditional upper bound on dissipative phase share: {float(ceiling):.9f}")
    # Truncate after j=499. The uniform tail bound applies at every spacelike t.
    assert F(1, 2*499+3) < F("0.001")
    for t in (0, 1, 4):
        lo, hi, count = pauli_shape(t, "1e-8")
        assert 0 < lo <= hi <= 1 and hi-lo <= F("1e-8")
        fine_low, fine_high, _ = pauli_shape(t, "1e-12")
        assert lo <= fine_low <= fine_high <= hi
        print(f"Q²/m²={t}: {count} terms; midpoint {float((lo+hi)/2):.10f}; width {float(hi-lo):.3g}")
    pl, ph = pi_bounds(10**22)
    alpha_inverse = F("137.035999206")
    lo, hi = 1/(2*ph*alpha_inverse), 1/(2*pl*alpha_inverse)
    assert F("0.0011614097318518") < lo <= hi < F("0.0011614097318520")
