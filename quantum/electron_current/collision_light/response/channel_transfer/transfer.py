"""Coherent exchange between detected and unobserved hydrogen collision channels."""

from copy import deepcopy
from dataclasses import dataclass
from functools import cache
from math import atan, cos, fsum, pi, radians, sin, sqrt, tan

from ... import readout
from .. import experiment, mixture

TARGET = experiment.COLUMNS / "target34.json"
PHOTON = (6.83, 7.54, 8.25)  # Williams 1981, 54.4 eV, 10 degrees, 2p only


def rotate(b, u, alpha):
    return b * cos(alpha) + u * sin(alpha), u * cos(alpha) - b * sin(alpha)


def _ports(columns, spin, defect):
    ground, *excited = columns
    if ground[0] != 0 or any(c[0] not in (1, 2) for c in excited):
        raise ValueError("Unexpected outgoing orbitals")
    elastic = abs(1 + complex(*ground[spin])) ** 2
    detected = fsum(abs(complex(*c[spin])) ** 2 for c in excited)
    remaining = 1 - elastic - detected
    if remaining < -defect - 1e-14:
        raise ValueError("Observed channels exceed the total outgoing probability")
    return sqrt(detected), sqrt(max(remaining, 0))


def _columns(run, angles, component):
    output = deepcopy(run)
    for energy, blocks in output["partials"].items():
        if float(energy) not in angles:
            continue
        alpha = angles[float(energy)]
        for row in blocks.values():
            columns = row["columns"]
            for spin in (2, 3):
                b, u = _ports(columns, spin, row["flux_error"])
                if component == "outgoing":
                    scale = rotate(b, u, alpha)[0] / b if b and u else 1
                elif component == "detected":
                    scale = 1 if b and u else 0
                elif component == "return":
                    scale = u / b if b and u else 0
                else:
                    raise ValueError("Unknown port component")
                for column in columns[1:]:
                    column[spin] = [scale * v for v in column[spin]]
    return output


def transform(run, angles):
    return _columns(run, angles, "outgoing")


def directions(run):
    energies = dict.fromkeys(map(float, run["partials"]), 0)
    return tuple(_columns(run, energies, name) for name in ("detected", "return"))


def _poly(c, x):
    value = 0.0
    for a in reversed(c):
        value = value * x + a
    return value


def _bisect(f, left, right):
    lower = f(left)
    if lower == 0:
        return left
    if f(right) == 0:
        return right
    if (lower > 0) == (f(right) > 0):
        raise ValueError("Calibration lies outside the increasing branch")
    for _ in range(58):
        x = (left + right) / 2
        mid = f(x)
        if mid == 0:
            return x
        if (mid > 0) == (lower > 0):
            left = x
        else:
            right = x
    return (left + right) / 2


def _turns(c, lo, hi):
    """Isolate sign-changing polynomial roots on its monotone subintervals."""
    while c and c[-1] == 0:
        c = c[:-1]
    if len(c) <= 1:
        return []
    cuts = [lo, *_turns([i * a for i, a in enumerate(c) if i], lo, hi), hi]
    f = lambda x: _poly(c, x)
    roots = [x for x in cuts[1:-1] if f(x) == 0]
    for l, h in zip(cuts, cuts[1:]):
        if f(l) * f(h) < 0:
            roots.append(_bisect(f, l, h))
    return sorted(roots)


@dataclass(frozen=True)
class Curve:
    # Numerator coefficients for x=tan(alpha/2), denominator (1+x²)².
    coefficients: tuple

    def value(self, alpha):
        x = tan(alpha / 2)
        return _poly(self.coefficients, x) / (1 + x * x) ** 2

    def stationary(self, lo, hi):
        a, b, c, d, e = self.coefficients
        derivative = (b, 2 * c - 4 * a, 3 * d - 3 * b, 4 * e - 2 * c, -d)
        return [2 * atan(x) for x in _turns(derivative, tan(lo / 2), tan(hi / 2))]

    def inverse(self, observed):
        if self.coefficients[1] <= 0:
            raise ValueError("The nominal channel has no increasing branch")
        # Restrict to continuous rotations connected to no transfer.
        bound = pi / 2
        turns = self.stationary(-bound, bound)
        lo = max([-bound] + [v for v in turns if v < 0])
        hi = min([bound] + [v for v in turns if v > 0])
        return _bisect(lambda a: self.value(a) - observed, lo, hi)

    def envelope(self, lo, hi):
        if not -pi < lo <= hi < pi:
            raise ValueError(
                "Angle interval crosses the half-angle coordinate boundary"
            )
        values = [self.value(a) for a in [lo, hi, *self.stationary(lo, hi)]]
        return min(values), max(values)


def curve(run, energy, angle, observable, modes=None):
    orbitals = {"two_s": (1,), "two_p": (2, 3), "excitation": (1, 2, 3)}[observable]
    full = readout.amplitudes(run, energy, angle)
    detected, returned = (
        readout.amplitudes(r, energy, angle, topup=False)
        for r in (modes if modes is not None else directions(run))
    )
    coefficients = [0.0] * 5
    for orbital in orbitals:
        speed, spins = full[orbital]
        for s, w in enumerate(readout.SPIN_WEIGHTS):
            f = spins[s]
            z = (f, 2 * returned[orbital][1][s], f - 2 * detected[orbital][1][s])
            weight = speed * w * (2 if orbital == 3 else 1)
            for i, a in enumerate(z):
                for j, b in enumerate(z):
                    coefficients[i + j] += weight * (a.conjugate() * b).real
    return Curve(tuple(coefficients))


def strip_weights(angles):
    if len(angles) < 2 or not (0 <= angles[0] < angles[-1] <= 180):
        raise ValueError("At least two angular samples are required")
    if any(a >= b for a, b in zip(angles, angles[1:])):
        raise ValueError("Samples must be in strictly increasing angular order")
    edges = [angles[0], *((a + b) / 2 for a, b in zip(angles, angles[1:])), angles[-1]]
    return [
        2 * pi * (cos(radians(a)) - cos(radians(b))) for a, b in zip(edges, edges[1:])
    ]


def angle_at(alpha100, alpha54, energy):
    w = (1 / sqrt(energy) - 0.1) / (1 / sqrt(54.4) - 0.1)
    return (1 - w) * alpha100 + w * alpha54


@cache
def calibrate():
    run = readout.archive(TARGET)
    modes = directions(run)
    rows = list(mixture.measurements())
    weights = strip_weights([r["angle_deg"] for r in rows])
    curves = [curve(run, 100, r["angle_deg"], "excitation", modes) for r in rows]
    total = Curve(
        tuple(
            fsum(w * c.coefficients[i] for w, c in zip(weights, curves))
            for i in range(5)
        )
    )
    counts = [
        fsum(w * r[k] for w, r in zip(weights, rows))
        for k in ("lower", "observed", "upper")
    ]
    photon = curve(run, 54.4, 10, "two_p", modes)
    return dict(
        mixture=total,
        photon=photon,
        count100=counts,
        alpha100=[total.inverse(y) for y in counts],
        alpha54=[photon.inverse(y) for y in PHOTON],
    )
