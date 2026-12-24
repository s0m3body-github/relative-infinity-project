"""Finite energy-dependent selection of an entire outgoing hydrogen encounter."""

from fractions import Fraction
from math import acos, ceil, floor, pi, sqrt

import numpy as np


def detector(pair, fraction):
    """Mix the two event records before dividing by the optical or particle count."""
    n0, d0, n1, d1 = np.asarray(pair, dtype=float).T
    if not 0 <= fraction <= 1 or np.any(d0 <= 0) or np.any(d1 <= 0):
        raise ValueError("Invalid encounter probability or detector normalization")
    return ((1 - fraction) * n0 + fraction * n1) / ((1 - fraction) * d0 + fraction * d1)


def window(pair, lower, upper):
    """Exact intersection for the supplied binary floating-point inputs; report rounding only at output."""
    left, right = Fraction(0), Fraction(1)
    lower_row = upper_row = constant_miss = None
    for i, (ends, lo, hi) in enumerate(zip(pair, lower, upper, strict=True)):
        n0, d0, n1, d1 = map(Fraction, map(float, ends))
        lo, hi = map(Fraction, map(float, (lo, hi)))
        if min(d0, d1) <= 0 or lo > hi:
            raise ValueError("Invalid detector band")
        for a, b, side in (
            (n0 - lo * d0, n1 - lo * d1, "low"),
            (hi * d0 - n0, hi * d1 - n1, "high"),
        ):
            if a == b:
                if a < 0:
                    constant_miss = [i, side]
            elif b > a:
                root = -a / (b - a)
                if root > left:
                    left, lower_row = root, [i, side]
            else:
                root = -a / (b - a)
                if root < right:
                    right, upper_row = root, [i, side]
    return dict(
        feasible=left <= right and constant_miss is None,
        bounds=[float(left), float(right)],
        lower_row=lower_row,
        upper_row=upper_row,
        constant_miss=constant_miss,
    )


def train(pair, observed, lower, upper):
    """Convex asymmetric squared loss of the absolute yields as a function of one fraction."""
    n0, d0, n1, d1 = np.asarray(pair).T
    obs, lo, hi = map(np.asarray, (observed, lower, upper))
    if not (
        np.all(d0 == 1) and np.all(d1 == 1) and np.all(lo < obs) and np.all(obs < hi)
    ):
        raise ValueError("Require absolute counts with positive signed errors")
    delta = n1 - n0

    def slope(p):
        residual = n0 + p * delta - obs
        return np.sum(
            delta * residual / np.where(residual >= 0, hi - obs, obs - lo) ** 2
        )

    if slope(0) >= 0:
        return 0.0
    if slope(1) <= 0:
        return 1.0
    left, right = 0.0, 1.0
    for _ in range(55):
        mid = (left + right) / 2
        if slope(mid) > 0:
            right = mid
        else:
            left = mid
    return (left + right) / 2


ION = 13.5984346  # Spectroscopic hydrogen ionization energy in eV, rounded.
EXCITATION = ION * 0.75
HARTREE_EV = 27.211386245981
HBAR_EV_FS = 0.6582119569
# Spectroscopic energy anchors use the hydrogenic level ratios.
SCALES = {
    "lyman-alpha": ("clock", EXCITATION),
    "lyman-beta": ("clock", ION * 8 / 9),
    "balmer-alpha": ("clock", ION * 5 / 36),
    "continuum": ("clock", ION),
    "bohr": ("length", 1.0),
    "2p-radius": ("length", 5.0),
    "2s-radius": ("length", 6.0),
    "2s-orbit": ("length", 2 * pi * 6),
    "2s-transit": ("transit", 6.0),
    "2s-round-trip": ("transit", 12.0),
    "exponential": ("dwell", EXCITATION),
    "threshold": ("threshold", 1.0),
}


def choices(scale):
    kind, _ = scale
    if kind == "threshold":
        return [(p, 0.0) for p in (0.0, -4.0, -2.0, -1.0, 1.0, 2.0, 4.0)]
    spreads = (0.0,) if kind == "dwell" else (0.0, 0.02, 0.10)
    return [(multiple, spread) for multiple in (0.5, 1.0, 2.0) for spread in spreads]


def probabilities(scale, multiple, spread, fit, sign, energies):
    """Apply one calibrated phase to every beam and atom. Lengths are in Bohr radii."""
    energies = np.append(np.asarray(energies, dtype=float), 100.0)
    if np.any(energies <= EXCITATION) or sign not in (-1, 1) or not 0 <= fit <= 1:
        raise ValueError("Invalid excited exit or training fraction")
    kind, value = scale
    excess = energies - EXCITATION
    k = np.sqrt(2 * excess / HARTREE_EV)
    if kind == "threshold":
        odds_factor = (k / k[-1]) ** multiple
        return (fit * odds_factor / (1 - fit + fit * odds_factor))[:-1]
    if kind in ("clock", "dwell"):
        phase = 2 * pi * multiple * excess / value
    elif kind == "length":
        phase = multiple * value * k
    elif kind == "transit":
        phase = multiple * value * (EXCITATION / HARTREE_EV) / k
    else:
        raise ValueError("Unknown collision phase")
    if kind == "dwell":
        visibility = 1 / np.hypot(1, phase)
        phase = np.arctan(phase)
    else:
        visibility = np.sinc(spread * phase / pi)
    # A finite visibility can restrict the best attainable 100 eV training fraction.
    if abs(visibility[-1]) < 1e-14:
        raise ValueError("Training phases are unidentifiable at a visibility zero")
    offset = sign * acos(float(np.clip((1 - 2 * fit) / visibility[-1], -1, 1)))
    return np.clip(
        (1 - visibility[:-1] * np.cos(offset + (phase[:-1] - phase[-1]))) / 2, 0, 1
    )


def delay_windows(bands, fraction100, sign, max_fs):
    """Intersect all cosine bands over a closed delay interval by enumerating their phase wraps."""
    if max_fs < 0 or sign not in (-1, 1):
        raise ValueError("Invalid delay domain or phase branch")
    possible = [(0.0, max_fs)]
    offset = sign * acos(1 - 2 * fraction100)
    for energy, (low, high) in bands.items():
        low, high = max(0.0, low), min(1.0, high)
        if low > high:
            return []
        slope = (energy - 100.0) / HBAR_EV_FS
        if slope == 0:
            if not low <= fraction100 <= high:
                return []
            continue
        a, b = acos(1 - 2 * low), acos(1 - 2 * high)
        q0, q1 = sorted((offset, offset + slope * max_fs))
        allowed = []
        for l, r in ((a, b), (-b, -a)):
            for turn in range(
                ceil((q0 - r) / (2 * pi)), floor((q1 - l) / (2 * pi)) + 1
            ):
                ends = sorted(
                    (
                        (l + 2 * pi * turn - offset) / slope,
                        (r + 2 * pi * turn - offset) / slope,
                    )
                )
                allowed.append(ends)
        pieces = sorted(
            (max(l, x), min(r, y))
            for x, y in possible
            for l, r in allowed
            if max(l, x) <= min(r, y)
        )
        possible = []
        for l, r in pieces:
            if possible and l <= possible[-1][1]:
                possible[-1] = (possible[-1][0], max(r, possible[-1][1]))
            else:
                possible.append((l, r))
        if not possible:
            break
    return possible


def threshold_weight(kind, ell, radius, energies):
    """Three finite access laws for a local encounter, with k set by the excitation exit."""
    e = np.asarray(energies, dtype=float)
    if np.any(e < EXCITATION) or ell not in (0, 1, 2) or radius <= 0:
        raise ValueError("Invalid exit momentum, angular momentum or radius")
    x = radius * np.sqrt(2 * (e - EXCITATION) / HARTREE_EV)
    if kind == "centrifugal":
        if ell == 0:
            return np.ones_like(x)
        if ell == 1:
            return x**2 / (1 + x**2)
        return x**4 / (9 + 3 * x**2 + x**4)
    optical = x ** (2 * ell + 1)
    if kind == "absorption":
        return -np.expm1(-optical)
    if kind == "competition":
        return optical / (1 + optical)
    raise ValueError("Unknown doorway access law")


def gated_clock(kind, ell, radius, fit, sign, energies):
    access = threshold_weight(kind, ell, radius, [*energies, 100.0])
    if access[-1] <= 0:
        raise ValueError("No accessible 100 eV training signal")
    conditional = float(np.clip(fit / access[-1], 0, 1))
    return access[:-1] * probabilities(
        SCALES["lyman-alpha"], 1.0, 0.0, conditional, sign, energies
    )
