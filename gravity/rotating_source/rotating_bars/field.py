"""Finite quadrature for two rotating slender sources and one even bending mode."""

from cmath import phase
from functools import lru_cache
from math import cos, cosh, degrees, pi, sin, sqrt

HALF_LENGTH = 0.49986 / 2
HALF_SPACING = 0.8 / 2
BETA = 4.730040744862704  # first non-rigid symmetric free-free beam root
MASS1 = 0.9708
MASS2 = 0.9718


@lru_cache(maxsize=256)
def spectrum(distance, harmonic, beam_bins=96, turn_bins=192):
    if (
        distance <= HALF_LENGTH
        or harmonic not in (2, 4)
        or beam_bins < 2
        or beam_bins % 2
        or turn_bins <= 2 * harmonic
    ):
        raise ValueError(
            "Use separated bars, an even Simpson grid and a resolved measured harmonic"
        )
    beam = []
    for j in range(beam_bins + 1):
        x = j / beam_bins - 0.5
        mode = cosh(BETA * x) / cosh(BETA / 2) + cos(BETA * x) / cos(BETA / 2)
        w = 1 if j in (0, beam_bins) else 4 if j % 2 else 2
        beam.append((-HALF_SPACING - x, mode * w / (3 * beam_bins)))
    total = 0j
    for j in range(turn_bins):
        theta = 2 * pi * j / turn_bins
        ux, uy = cos(theta), sin(theta)
        force = 0.0
        for dx, weight in beam:
            parallel = dx * ux + distance * uy
            transverse = -dx * uy + distance * ux
            s, t = parallel - HALF_LENGTH, parallel + HALF_LENGTH
            a, b = sqrt(s * s + transverse**2), sqrt(t * t + transverse**2)
            along = 2 * parallel / (a * b * (a + b))
            normal = transverse * (a + b) / (a * b * (a * b + s * t + transverse**2))
            force += weight * (uy * along + ux * normal)
        total += force * complex(cos(harmonic * theta), sin(harmonic * theta))
    return 2 * total / turn_bins


def angle(distance, harmonic, rotation, beam_bins=96, turn_bins=192):
    z = spectrum(distance, harmonic, beam_bins, turn_bins)
    a, b = rotation.split("-")
    if a not in ("CCW", "CW") or b not in ("CCW", "CW"):
        raise ValueError("Unknown shaft orientation")
    # Reflect the second source about the beam midplane; CW reverses time.
    left = z if a == "CCW" else z.conjugate()
    right = z.conjugate() if b == "CCW" else z
    return degrees(phase((MASS1 * left + MASS2 * right) / z.real))
