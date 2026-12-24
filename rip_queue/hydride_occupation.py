"""Independent, conditional hydride bound on a repulsive 1s-pair projector."""

import json
from itertools import product
from math import sqrt

import numpy as np
from numpy.polynomial.laguerre import laggauss

# Fixed-proton Coulomb affinity rounded outwards in Hartree.
GAP_LOW, GAP_HIGH = 0.0277509, 0.0277511
WAVENUMBERS_PER_HARTREE = 219474.63136


def trial(a, b, correlation, order=6):
    """Rayleigh quotient and 1s-product overlap for a symmetric correlated state."""
    nodes, weights = laggauss(order)
    cubature = np.einsum("i,j,k->ijk", weights, weights, weights)

    def integral(left, right):
        a, b, c = left
        A, B, C = right
        rates = np.array([a + b + A + B, a + A, b + B])
        x, y, z = np.meshgrid(*(nodes / rate for rate in rates), indexing="ij")
        r, s, u = x + y, x + z, y + z
        f, g = 1 + c * u, 1 + C * u
        fr, fs, gr, gs = -a * f, -b * f, -A * g, -B * g
        cs_r = (r * r - s * s + u * u) / (2 * r * u)
        cs_s = (s * s - r * r + u * u) / (2 * s * u)
        kinetic = (
            fr * gr
            + fs * gs
            + 2 * c * C
            + (fr * C + c * gr) * cs_r
            + (fs * C + c * gs) * cs_s
        ) / 2
        # The same omitted angular constant multiplies every integral.
        w = cubature * r * s * u / rates.prod()
        return np.array(
            [
                np.sum(w * f * g),
                np.sum(w * (kinetic + (-1 / r - 1 / s + 1 / u) * f * g)),
            ]
        )

    parts = [(a, b, correlation), (b, a, correlation)]
    norm, energy = sum(integral(i, j) for i, j in product(parts, repeat=2))
    orbital = (1.0, 1.0, 0.0)
    overlap = sum(integral(i, orbital)[0] for i in parts)
    return energy / norm, overlap / sqrt(norm * integral(orbital, orbital)[0])


def overlap_floor(a, b):
    # Positive overlaps are amplitudes. Use the triangle inequality for state angles.
    return max(0.0, a * b - sqrt(max(0.0, 1 - a * a) * max(0.0, 1 - b * b)))


def limit(allowed_shift_cm):
    if allowed_shift_cm < 0:
        raise ValueError(
            "A positive energy penalty needs a nonnegative shift allowance"
        )
    e, amp = trial(1.075, 0.48, 0.31)
    fidelity = (-0.5 - e) / GAP_HIGH
    bare_amp = overlap_floor(amp, sqrt(fidelity))
    delta = allowed_shift_cm / WAVENUMBERS_PER_HARTREE
    loaded_amp = overlap_floor(bare_amp, sqrt(max(0.0, 1 - delta / GAP_LOW)))
    return {
        "trial_hartree": e,
        "trial_amplitude": amp,
        "bare_overlap_lower": bare_amp,
        "loaded_overlap_lower": loaded_amp,
        "allowed_shift_cm": allowed_shift_cm,
        "upper_hartree": delta / loaded_amp**2 if loaded_amp else None,
    }


def experimental_limit(extra_correction_cm=0.0):
    if extra_correction_cm < 0:
        raise ValueError("Extra correction allowance cannot be negative")
    return limit(6083.06447 + 2 * 0.00068 - (6082.99 - 2 * 0.15) + extra_correction_cm)


if __name__ == "__main__":
    print(
        json.dumps(
            {str(extra): experimental_limit(extra) for extra in (0.0, 1.0, 10.0)},
            indent=2,
        )
    )
