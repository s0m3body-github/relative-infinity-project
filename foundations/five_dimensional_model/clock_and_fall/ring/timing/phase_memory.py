"""Causal unit-gain returns of an atom's differential phase, read at recombination."""

import cmath
from math import exp, expm1, fsum, hypot, isclose, isfinite, pi


def delayed_phase(prefix, step, delay):
    """Linear between successive integrated phase samples. Times start at the split."""
    if len(prefix) < 2 or step <= 0 or delay < 0 or not isfinite(step + delay):
        raise ValueError(
            "Require a finite nonnegative delay and a positive sampling interval."
        )
    if prefix[0] != 0:
        raise ValueError(
            "The coincident paths must start with zero differential phase."
        )
    remaining = max(0.0, len(prefix) - 1 - delay / step)
    left = min(int(remaining), len(prefix) - 2)
    return prefix[left] + (remaining - left) * (prefix[left + 1] - prefix[left])


def mixture_phase(prefix, step, returns):
    returns = tuple(returns)
    if any(w < 0 or not isfinite(w) for _, w in returns) or not isclose(
        fsum(w for _, w in returns), 1.0, rel_tol=0.0, abs_tol=1e-12
    ):
        raise ValueError(
            "A passive normalized response requires nonnegative weights summing to one."
        )
    return fsum(w * delayed_phase(prefix, step, delay) for delay, w in returns)


def exponential_phase(prefix, step, tau):
    """Exact exponential average of a linearly interpolated prefix."""
    if tau < 0 or not isfinite(tau):
        raise ValueError("Require a finite nonnegative response time.")
    prompt = delayed_phase(prefix, step, 0.0)
    if tau == 0:
        return prompt
    decay = exp(-step / tau)
    held = 0.0
    for left, right in zip(prefix, prefix[1:]):
        held = decay * held + (right - left)
    return prompt - held * (tau * -expm1(-step / tau) / step)


def negative_weight(gamma, omega):
    """Integrated magnitude of the negative lobes of a unit-gain damped oscillator."""
    if min(gamma, omega) <= 0 or not isfinite(gamma + omega):
        raise ValueError("The oscillation and decay rates must be finite and positive.")
    exponent = -pi * gamma / omega
    return exp(exponent) / -expm1(exponent)


def curvature_contrast(clouds):
    low, middle, high = clouds
    return (high - middle) - (middle - low)


def oscillator_phase(prefix, step, gamma, omega):
    """Stable second-order material mode, initially at rest."""
    negative_weight(gamma, omega)
    prompt = delayed_phase(prefix, step, 0.0)
    q = complex(gamma, -omega)
    decay = cmath.exp(-q * step)
    held = 0j
    for left, right in zip(prefix, prefix[1:]):
        held = decay * held + (right - left)
    z = prompt - held * (1 - decay) / (q * step)
    return z.real + gamma / omega * z.imag


def late_fraction_bound(early_maximum, required_minimum):
    """The short instrument receives zero signal for returns at or beyond its close."""
    if early_maximum <= 0 or required_minimum > early_maximum:
        raise ValueError("No compatible probability bound from these phase endpoints.")
    return min(1.0, 1.0 - required_minimum / early_maximum)


def lower_with_late_fraction(early_minimum, late_minimum, late_maximum):
    if not 0 <= late_maximum <= 1:
        raise ValueError("A fraction must lie between zero and one.")
    return early_minimum - late_maximum * max(0.0, early_minimum - late_minimum)


def pointwise_lower_pull(
    early, late, early_position_se, late_position_se, fraction, observed, se
):
    phase = lower_with_late_fraction(early, late, fraction)
    position_se = early_position_se + fraction * max(
        0.0, late_position_se - early_position_se
    )
    return max(0.0, phase - observed) / hypot(se, position_se)
