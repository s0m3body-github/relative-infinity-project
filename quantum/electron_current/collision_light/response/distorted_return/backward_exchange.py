"""A finite outgoing encounter below J=5, before the frozen detector phase average."""

from math import copysign, cos, fsum, hypot, pi, sin
import numpy as np
from ... import angular


DONORS = ("dipole", "ground", "singlet-ground")
WINDOWS = {"J0-1": range(2), "J2-4": range(2, 5), "J0-4": range(5)}


def orbital_signs(target):
    """Fix the target basis gauge with the signed 1s–2s r² and 1s–2p r moments."""
    signs = []
    for level, power in ((1, 2), (2, 1)):
        terms = [
            v * r**power
            for r, v in zip(target["edge"], target["overlaps"][level], strict=True)
        ]
        moment = fsum(terms)
        if abs(moment) <= 1e-10 * fsum(map(abs, terms)):
            raise ValueError("Indeterminate orbital sign")
        signs.append(copysign(1, moment))
    return tuple(signs)


def rotate(columns, j, donor, signs, theta, *, phase=0.0):
    """Apply exp(i theta G) to the flux-normalized outgoing column at fixed J and spin."""
    elastic_p = donor in ("elastic-p", "singlet-elastic-p")
    if donor not in DONORS and not elastic_p:
        raise ValueError("Unknown excited-state coupling")
    keys = [(row[0], row[1]) for row in columns]
    s = keys.index((0 if elastic_p else 1, j))
    if donor == "dipole" or elastic_p:
        ells = [ell for ell in (j - 1, j + 1) if ell >= 0]
        sources = [keys.index((2, ell)) for ell in ells]
        raw = [angular.coulomb(0, j, 1, ell, j, 1) for ell in ells]
        gauge = signs[1] if elastic_p else signs[0] * signs[1]
        direction = [v / hypot(*raw) * gauge for v in raw]
    else:
        sources = [keys.index((0, j))]
        direction = [signs[0]]
    out = [list(row) for row in columns]
    defect = 0.0
    gain = complex(cos(phase), sin(phase))
    for spin in (0,) if donor in ("singlet-ground", "singlet-elastic-p") else (0, 1):
        idx = 2 + spin
        incident = int(donor in ("ground", "singlet-ground"))
        old_s = complex(*columns[s][idx]) + int(elastic_p)
        old = [complex(*columns[k][idx]) + incident for k in sources]
        bright = sum(d * v for d, v in zip(direction, old, strict=True))
        new_s = cos(theta) * old_s + 1j * sin(theta) * (gain * bright)
        delta = (cos(theta) - 1) * bright + 1j * sin(theta) * (gain.conjugate() * old_s)
        new = [v + d * delta for v, d in zip(old, direction, strict=True)]
        difference = (
            abs(new_s) ** 2
            - abs(old_s) ** 2
            + fsum(abs(b) ** 2 - abs(a) ** 2 for a, b in zip(old, new, strict=True))
        )
        defect = max(defect, abs(difference))
        out[s][idx] = [new_s.real - int(elastic_p), new_s.imag]
        for k, v in zip(sources, new, strict=True):
            out[k][idx] = [v.real - incident, v.imag]
    return out, defect


def rotated_packet(
    packet, energy, donor, window, theta, *, reverse_odd=False, phase=0.0
):
    key = str(float(energy))
    sectors = packet["partials"][key].copy()
    if set(sectors) != {str(j) for j in range(113)}:
        raise ValueError("Require the complete 113 partial waves")
    signs = orbital_signs(packet["target"])
    worst = 0.0
    for j in WINDOWS[window]:
        pulse = -theta if reverse_odd and j % 2 else theta
        cols, defect = rotate(
            sectors[str(j)]["columns"], j, donor, signs, pulse, phase=phase
        )
        sectors[str(j)] = dict(columns=cols)
        worst = max(worst, defect)
    if worst > 1e-13:
        raise ArithmeticError("Outgoing exchange failed its sector flux identity")
    return dict(packet, partials={key: sectors}), worst


def basis(theta):
    theta = np.asarray(theta)
    return np.stack(
        (
            np.ones_like(theta),
            np.cos(theta),
            np.sin(theta),
            np.cos(2 * theta),
            np.sin(2 * theta),
        ),
        axis=-1,
    )


def harmonics(values):
    """Real Fourier coefficients from five equispaced evaluations of a quadratic intensity."""
    weights = basis(2 * pi * np.arange(5) / 5).T / 5
    weights[1:] *= 2
    return weights @ np.asarray(values)


def even(coefficients):
    result = np.array(coefficients, copy=True)
    result[[2, 4]] = 0
    return result
