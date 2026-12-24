"""Exact finite checks for relative energy concentration and a proposed phase–loss law."""
from fractions import Fraction as F

from gravity.orbits.finite_frame_dragging import cos_bounds
from gravity.static_fields.finite_gravity import rational
from gravity.field_equations.hajduch import pi_bounds


def squared_size(samples):
    """Energy-weighted mean square distance from the energy centroid, in a plane."""
    samples = [tuple(map(rational, row)) for row in samples]
    if not samples or any(e <= 0 for e, _, _ in samples):
        raise ValueError("Give at least one positive energy packet.")
    energy = sum(e for e, _, _ in samples)
    x0 = F(sum(e*x for e, x, _ in samples), energy)
    y0 = F(sum(e*y for e, _, y in samples), energy)
    return sum(e*((x-x0)**2 + (y-y0)**2) for e, x, y in samples) / energy


def trap_comparison():
    """Arithmetic enclosures at the Fan et al. rounded frequency and linewidth."""
    a = F("0.00115965218059")
    uncertainty = F("0.00000000000013")
    frequency, observed_width = F(149 * 10**9), F("0.06")  # Hz
    scale = 10**22
    pi_lo, pi_hi = pi_bounds(scale)
    # Include one reported standard uncertainty on the anomaly, as an input range.
    angle_lo, angle_hi = 2*pi_lo*(a-uncertainty), 2*pi_hi*(a+uncertainty)
    q_lo = cos_bounds(angle_hi, scale)[0]
    q_hi = cos_bounds(angle_lo, scale)[1]
    assert 0 < q_lo <= q_hi < 1
    loss = 1-q_hi**2, 1-q_lo**2
    # Half-maximum formula in the note. Use arcsin(x) >= x and
    # arcsin(x) <= x/(1-x²), with q <= sqrt(q) <= 1, to enclose it.
    x_hi = (1-q_lo)/(2*q_lo)
    assert x_hi < 1
    width_lo = frequency*(1-q_hi)/pi_hi
    width_hi = 2*frequency*x_hi/(pi_lo*(1-x_hi**2))
    maximum_coherence_loss = pi_hi * observed_width / frequency
    return loss, (width_lo, width_hi), maximum_coherence_loss


if __name__ == "__main__":
    samples = [(2, 1, 0), (1, -2, 3), (3, 0, 2)]
    # Any common rotation and contraction scales the centered second moment
    # exactly; translation here includes any change of the chosen origin.
    for c, s in [(F(3, 5), F(4, 5)), (F(5, 13), F(12, 13))]:
        q = F(3, 4)
        updated = [(e, 8 + q*(c*x-s*y), -2 + q*(s*x+c*y)) for e,x,y in samples]
        assert squared_size(updated) == q**2 * squared_size(samples)
    for t in (F(0), F(1, 3), F(-2, 5)):
        # A = a+i*b, B = 1-A. The columns of the exchange matrix (A,B;B,A)
        # are orthonormal, and Re(A) = |A|² in this particular model.
        a, b = 1/(1+t*t), t/(1+t*t)
        assert a*a+b*b == a
        assert a*a+b*b + (1-a)**2+b*b == 1
        assert a*(1-a)-b*b == 0
    loss, width, max_loss = trap_comparison()
    assert F("5.30e-5") < loss[0] <= loss[1] < F("5.32e-5")
    assert 1_250_000 < width[0] <= width[1] < 1_270_000
    assert max_loss < F("1.27e-12")
    print(f"Excitation loss per turn: {float(loss[0]):.6g} to {float(loss[1]):.6g}")
    print(f"Intrinsic linewidth bounded between {float(width[0]):.1f} and {float(width[1]):.1f} Hz")
    print(f"Observed linewidth: 0.06 Hz. Per-turn coherence loss ceiling approximately {float(max_loss):.3g}")
