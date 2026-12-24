"""Two printed detunings in Pellegrino et al., Applied Physics Letters 112, 161110.

Run from the project root with python3 -S -m quantum.energy_exchange.cavity_emission.pellegrino
Source: https://pure.tue.nl/ws/files/96758550/1.5026803.pdf (Figs. 3 and 4).
Frequencies are in THz and lifetimes in ns. The three loss rates are measured
linewidths. The outer resonances cross at the central cavity frequency in this
pilot. The effective loss is the authors' mode-weighted linewidth. Only the
far-detuned lifetime calibrates the emission scale.
"""

from fractions import Fraction as F
from itertools import product
from math import acos, cos, pi, sqrt

from foundations.finite_math.matrix_membrane.loop import connected_link
from gravity.static_fields.finite_gravity import rational


J_LEFT, J_RIGHT = F(".046"), F(".053")
J_ERROR = F(".001")
K_LEFT, K_CENTER, K_RIGHT = F(".047"), F(".034"), F(".053")
NEAR, FAR = F("-.08"), F("-.28")
T_NEAR, T_FAR, T_LEAK = F("1.14"), F(".61"), F("2.45")
T_NEAR_ERROR, T_FAR_ERROR, T_LEAK_ERROR = F(".03"), F(".02"), F(".10")
SOURCE = "https://pure.tue.nl/ws/files/96758550/1.5026803.pdf"


def outer_frequencies(detuning):
    """Fig. 3 tuning slopes, with the origin of both resonances at the target."""
    detuning = rational(detuning)
    slope_ratio = F("1.03")
    return 2 * detuning * slope_ratio / (1 + slope_ratio), -2 * detuning / (
        1 + slope_ratio
    )


def mode_response(detuning, left, right):
    """Enclose center participation / mode linewidth on the middle eigenbranch."""
    f_left, f_right = outer_frequencies(detuning)
    left, right = rational(left), rational(right)
    if min(left, right) <= 0:
        raise ValueError("Both measured links require positive coupling magnitudes.")
    if f_left == f_right:
        return F(0), F(0)
    left = connected_link((left, 0), (1, 0))[0][1][0]
    right = connected_link((right, 0), (1, 0))[0][1][0]
    lo, hi = sorted((f_left, f_right))
    for _ in range(80):
        x = (lo + hi) / 2
        # This secular function is increasing between the two outer poles.
        residual = x - left**2 / (x - f_left) - right**2 / (x - f_right)
        if residual == 0:
            lo = hi = x
            break
        if residual < 0:
            lo = x
        else:
            hi = x

    # Relative to unit central amplitude, the two end amplitudes are J/(x-f).
    # Each squared amplitude is monotone between these bounds on the eigenvalue.
    inverse_low = inverse_high = K_CENTER
    for pole, hop, linewidth in ((f_left, left, K_LEFT), (f_right, right, K_RIGHT)):
        terms = [linewidth * (hop / (x - pole)) ** 2 for x in (lo, hi)]
        inverse_low += min(terms)
        inverse_high += max(terms)
    return 1 / inverse_high, 1 / inverse_low


def predicted_ratio(offset=F(0), left=J_LEFT, right=J_RIGHT):
    near_lo, near_hi = mode_response(NEAR + offset, left, right)
    far_lo, far_hi = mode_response(FAR + offset, left, right)
    return near_lo / far_hi, near_hi / far_lo


def finite_ratio(left, right):
    lo, hi = predicted_ratio(left=left, right=right)
    return (lo + hi) / 2


def reference_response(detuning, left, right):
    """Conventional three-mode Hamiltonian, with the spectral projector from its cubic."""
    a, b = map(float, outer_frequencies(detuning))
    if a == b:
        return 0.0
    j, k = float(left), float(right)
    center = (a + b) / 3
    scale = sqrt(
        ((a - center) ** 2 + center**2 + (b - center) ** 2 + 2 * (j * j + k * k)) / 6
    )
    det = (
        -(a - center) * center * (b - center)
        - (a - center) * k * k
        - (b - center) * j * j
    )
    angle = acos(max(-1.0, min(1.0, det / (2 * scale**3)))) / 3
    mode = center + 2 * scale * cos(angle - 2 * pi / 3)
    # Principal minors of mode*I-H give site weights after division by p'(mode).
    # The common factor cancels between center weight and weighted linewidth.
    wl = mode * (mode - b) - k * k
    wc = (mode - a) * (mode - b)
    wr = mode * (mode - a) - j * j
    return wc / (float(K_LEFT) * wl + float(K_CENTER) * wc + float(K_RIGHT) * wr)


def reference_ratio(left, right):
    return reference_response(NEAR, left, right) / reference_response(FAR, left, right)


def lifetime(ratio, far_time, leak_time):
    """Transfer the far cavity-emission rate and restore the common leakage rate."""
    return 1 / (ratio / far_time + (1 - ratio) / leak_time)


def forecast(rate_ratio):
    """Near-setting lifetime and propagated input error at fixed printed detunings."""
    ratio = rate_ratio(J_LEFT, J_RIGHT)
    prediction = lifetime(ratio, T_FAR, T_LEAK)
    far_error = prediction**2 * ratio * T_FAR_ERROR / T_FAR**2
    leak_error = prediction**2 * (1 - ratio) * T_LEAK_ERROR / T_LEAK**2
    variance = far_error**2 + leak_error**2
    for dl, dr in ((J_ERROR, 0), (0, J_ERROR)):
        upper = lifetime(rate_ratio(J_LEFT + dl, J_RIGHT + dr), T_FAR, T_LEAK)
        lower = lifetime(rate_ratio(J_LEFT - dl, J_RIGHT - dr), T_FAR, T_LEAK)
        variance += ((upper - lower) / 2) ** 2
    return prediction, variance


def main():
    far_rate = 1 / T_FAR - 1 / T_LEAK
    observed = (1 / T_NEAR - 1 / T_LEAK) / far_rate
    # Each printed lifetime fit is treated as independent, with one shared leak input.
    errors = (
        T_NEAR_ERROR / T_NEAR**2,
        observed * T_FAR_ERROR / T_FAR**2,
        (1 - observed) * T_LEAK_ERROR / T_LEAK**2,
    )
    observed_se = sqrt(sum((term / far_rate) ** 2 for term in errors))
    lo, hi = predicted_ratio()
    assert 0 <= hi - lo < F(1, 10**20)
    predicted_lifetime = lifetime((lo + hi) / 2, T_FAR, T_LEAK)
    print(
        f"Measured near/far extra emission rate {float(observed):.4f} ± {observed_se:.4f}"
    )
    print(
        f"Nominal ratio {float((lo + hi) / 2):.4f}, predicted near lifetime {float(predicted_lifetime):.4f} ns"
    )
    corners = [
        predicted_ratio(left=J_LEFT + a, right=J_RIGHT + b)
        for a, b in product((-J_ERROR, J_ERROR), repeat=2)
    ]
    print(
        "Ratio at the four coupling-error corners",
        float(min(pair[0] for pair in corners)),
        float(max(pair[1] for pair in corners)),
    )
    for shift_ghz in (10, 15, 20):
        lo, hi = predicted_ratio(F(shift_ghz, 1000))
        print(
            f"Trial common shift of the detuning axis {shift_ghz:+d} GHz, ratio {float((lo+hi)/2):.4f}"
        )


if __name__ == "__main__":
    main()
