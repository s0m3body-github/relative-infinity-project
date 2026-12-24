"""Use local photon recoil to distinguish a varying rest mass from a clock one-form."""

from fractions import Fraction as F

from .controller import rate_mass
from .exchange import scatter


def recoil(mass, direction):
    event = scatter(mass, "body", direction)
    incident = event[1][2][0]
    outgoing = event[3][2][0]
    return (incident / outgoing - 1) / (1 - direction[0])


def diagnose():
    m, q = F(2), F(1, 10)
    n = F(101, 100)
    direction = (F(3, 5), F(4, 5), 0)
    effective = rate_mass(m, q, 1 / n, 1)
    initial = recoil(m, direction)
    upper = recoil(effective, direction)

    # Exact divided difference of the recoil for this rest-mass law, including
    # its regular extension to n=1. The incident photon energy is one.
    def change_per_lapse(lapse):
        return -q * (lapse + 1) / (2 * lapse**2 * m * rate_mass(m, q, 1 / lapse, 1))

    assert (upper - initial) / (n - 1) == change_per_lapse(n)
    return {
        "initial_recoil": initial,
        "upper_recoil": upper,
        "recoil_inferred_lift": n * initial / upper - 1,
        "static_scalar_lift": (n * effective - m) / m,
        "scalar_recoil_slope": change_per_lapse(F(1)) / initial,
        "scalar_release_excess": q / m,
        "reference_recoil_change": recoil(rate_mass(F(3), 0, 1 / n, 1), direction)
        - recoil(F(3), direction),
    }


def clock_form(dt, lapse, ticks, reference):
    """Integral of dχ/√X − dχ/√X* on a stationary, positively ticking site."""
    rate = ticks / (lapse * dt)
    return ticks / rate - ticks / reference


def one_form():
    m, q, capacity = F(2), F(1, 10), F(4)
    n, dt, reference = F(101, 100), F(3, 4), F(1)
    gap = F(1, 5)
    ticks = dt * reference
    lower = clock_form(dt, 1, ticks, reference)
    upper = clock_form(dt, n, ticks, reference)
    # At the two static equilibria L=C v²/2 + q v/ω* − n(m+q).
    # The clock norm removes the size of its rate from the first term of the form.
    inertia = capacity * (1 + 1 / n)
    conserved = inertia + q / reference

    def endpoint(lapse):
        v = (conserved - q / reference) / inertia
        energy = inertia * v * v / 2 + lapse * (m + q)
        return v, energy

    v1, h1 = endpoint(1)
    v2, h2 = endpoint(n)

    def internal_gap(lapse, integral):
        def action(level):
            return -level * lapse * dt - q * integral

        return (action(m) - action(m + gap)) / (lapse * dt)

    # In a local scattering event the same constant one-form acts on the
    # incoming and outgoing material leg. Its energy cancels in conservation.
    def local_recoil(lapse, integral):
        incident = F(1)
        cosine = F(3, 5)
        shift = q * integral / (dt * lapse)
        initial = m + shift + incident
        available = initial - shift
        scattered = (available**2 - m**2 - incident**2) / (
            2 * (available - incident * cosine)
        )
        p_squared = incident**2 + scattered**2 - 2 * incident * scattered * cosine
        assert (initial - scattered - shift) ** 2 == m**2 + p_squared
        return (incident / scattered - 1) / (1 - cosine)

    return {
        "equal_local_recoil_difference": local_recoil(n, upper)
        - local_recoil(1, lower),
        "equal_local_gap_difference": internal_gap(n, upper) - internal_gap(1, lower),
        "closed_lift_ratio": (h2 - h1) / (m * (n - 1)),
        "closed_clock_rate_change": v2 - v1,
        "initial_energy": h1,
        "final_energy": h2,
        "loop_clock_work": q * (upper - lower),
        "time_relabel_error": clock_form(dt * 3, n / 3, ticks, reference) - upper,
        "scalar_clock_relabel_error": clock_form(dt, n, ticks * 7, reference * 7)
        - upper,
    }
