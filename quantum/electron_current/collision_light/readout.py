"""Reconstruct collision intensities and the photon polarization from the same three outgoing orbitals."""

import json
from functools import cache
from math import cos, sin, sqrt, fsum, hypot, radians, pi
from pathlib import Path
from .angular import harmonic, cg, sign
from quantum.electron_current.radiation.impact import HARTREE_EV

DATA = Path(__file__).parent / "data"
SPIN_WEIGHTS = (0.25, 0.75)


@cache
def archive(path):
    return json.loads(Path(path).read_text())


def spherical_bessel(l, x):
    if l == 2:
        if abs(x) < 0.5:
            t = x*x
            return t/15 * (1 + t*(-1/14 + t*(1/504 + t*(-1/33264 + t/3459456))))
        return (3*(sin(x)/x - cos(x))/x - sin(x))/x
    if l not in (0, 1):
        raise ValueError("The collision detector supports s, p and d orbitals")
    if abs(x) < 0.02:
        if l == 0:
            return 1 + x * x * (-1 / 6 + x * x * (1 / 120 - x * x / 5040))
        return x * (1 / 3 + x * x * (-1 / 30 + x * x * (1 / 840 - x * x / 45360)))
    return sin(x) / x if l == 0 else (sin(x) / x - cos(x)) / x


def amplitudes(run, energy, angle, lmax=None, born_only=False, topup=True):
    """The scattered electron is in the positive-x half-plane; incident beam along positive z."""
    target = run["target"]
    incident = sqrt(2 * energy / HARTREE_EV)
    theta = radians(angle)
    cosine, sine = cos(theta), sin(theta)
    by_l = run["partials"][str(float(energy))]
    maximum = run["settings"]["lmax"] if lmax is None else lmax
    if maximum > run["settings"]["lmax"]:
        raise ValueError("Missing requested partial waves")
    result = []
    for a, l, m in ((0, 0, 0), (1, 0, 0), (2, 1, 0), (2, 1, 1)):
        k = sqrt(incident**2 + 2 * (target["energies"][0] - target["energies"][a]))
        qz = incident - k * cosine
        q = hypot(k * sine, qz)
        if a == 0 and q * target["edge"][-1] < 0.02:
            # Charge neutrality is exact. Evaluate (1-j0(qr))/q^2 without subtraction.
            born = fsum(
                w * r * r * (1 / 3 + (q * r) ** 2 * (-1 / 60 + (q * r) ** 2 / 2520))
                for w, r in zip(target["overlaps"][0], target["edge"])
            )
        else:
            moment = fsum(
                w * spherical_bessel(l, q * r)
                for r, w in zip(target["edge"], target["overlaps"][a])
            )
            charge = 1j**l * sqrt(4 * pi) * sign(m) * harmonic(l, m, qz / q) * moment
            born = -2 * (charge - (a == 0)) / q**2
        spins = [born if topup or born_only else 0j for _ in SPIN_WEIGHTS]
        if not born_only:
            for L in range(maximum + 1):
                for label, j, singlet, triplet, first in by_l[str(L)]["columns"]:
                    if label != a:
                        continue
                    factor = (
                        sqrt(pi * (2 * L + 1))
                        / (1j * sqrt(incident * k))
                        * 1j ** (L - j)
                        * cg(l, m, j, -m, L)
                        * harmonic(j, -m, cosine)
                    )
                    for i, pair in enumerate((singlet, triplet)):
                        spins[i] += factor * (
                            complex(*pair) - (1j * first if topup else 0)
                        )
        result.append((k / incident, spins))
    return result


def intensities(run, energy, angle, **options):
    values = amplitudes(run, energy, angle, **options)

    def norm(a):
        speed, spin = values[a]
        return speed * sum(w * abs(z) ** 2 for w, z in zip(SPIN_WEIGHTS, spin))

    elastic, two_s, zero, one = map(norm, range(4))
    trace = zero + 2 * one
    _, a0 = values[2]
    speed, a1 = values[3]
    # The published definition is <a_1 a_0*> for R and I.
    coherence = (
        speed
        * sum(w * v * u.conjugate() for w, v, u in zip(SPIN_WEIGHTS, a1, a0))
        / trace
    )
    lam = zero / trace
    p1, p2, p3 = (
        2 * lam - 1,
        -2 * sqrt(2) * coherence.real,
        2 * sqrt(2) * coherence.imag,
    )
    return dict(
        elastic=elastic,
        excitation=two_s + trace,
        ratio=elastic / (two_s + trace),
        two_s=two_s,
        two_p=trace,
        lam=lam,
        real=coherence.real,
        imag=coherence.imag,
        p1=p1,
        p2=p2,
        p3=p3,
        degree=hypot(p1, p2, p3),
    )
