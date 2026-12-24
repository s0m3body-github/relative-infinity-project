"""Two local transitions driven periodically and coupled by bidirectional radiation."""

from cmath import exp
from math import pi, sqrt


def _solve2(m, v):
    a, b, c, d = m
    det = a * d - b * c
    return ((d * v[0] - b * v[1]) / det, (a * v[1] - c * v[0]) / det)


def stokes(
    alpha,
    detuning=0,
    reverse=False,
    *,
    centres=(0.0, 0.0),
    radiative=(2.2, 2.2),
    coherence=(3.9, 4.3),
    amplitude=(30.0, 30.0),
    order=8,
    mutual=True,
    phase_factor=None,
):
    """Return reflected and transmitted coherent powers in the first lower sideband.

    All frequencies are in MHz (angular frequencies divided by 2 pi).
    The harmonic convention follows the authors' archived scattering matrices.
    """
    phi = pi / 2
    sign = -1 if reverse else 1
    drive = (
        sqrt(radiative[0]) * exp(-0.5j * sign * phi),
        sqrt(radiative[1]) * exp(0.5j * sign * phi),
    )
    if phase_factor is None:
        phase_factor = exp(1j * alpha)
    upper = (amplitude[0] / 2, amplitude[1] * phase_factor / 2)
    lower = tuple(v.conjugate() for v in upper)
    cross = -1j * sqrt(radiative[0] * radiative[1]) * exp(1j * phi) if mutual else 0
    responses = []
    prev = (0j, 0j)
    inverse = (0j, 0j, 0j, 0j)
    for n in range(-order, order + 1):
        base = n * 20 - detuning
        a = centres[0] + base - 1j * coherence[0] - lower[0] * inverse[0] * upper[0]
        b = cross - lower[0] * inverse[1] * upper[1]
        c = cross - lower[1] * inverse[2] * upper[0]
        d = centres[1] + base - 1j * coherence[1] - lower[1] * inverse[3] * upper[1]
        rhs = drive if n == 0 else (0j, 0j)
        prev = _solve2(
            (a, b, c, d), (rhs[0] - lower[0] * prev[0], rhs[1] - lower[1] * prev[1])
        )
        det = a * d - b * c
        inverse = (d / det, -b / det, -c / det, a / det)
        responses.append((prev, inverse))
    nxt = (0j, 0j)
    for i in range(2 * order, order - 2, -1):
        y, (a, b, c, d) = responses[i]
        x, z = upper[0] * nxt[0], upper[1] * nxt[1]
        nxt = (y[0] - a * x - b * z, y[1] - c * x - d * z)
    return (
        abs(drive[0] * nxt[0] + drive[1] * nxt[1]) ** 2,
        abs(drive[0].conjugate() * nxt[0] + drive[1].conjugate() * nxt[1]) ** 2,
    )
