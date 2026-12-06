"""A temporary spherical mode sampled on entrance and on return."""

from dataclasses import dataclass
import cmath
from functools import cache
from math import cos, exp, fsum, pi, sin, sqrt
from statistics import median

from ... import readout, records
from .. import mixture
from . import transfer


def overlap(x):
    """Uniform ball of unit radius averaged over the incident phase."""
    if abs(x) < 0.5:
        term = 1.0
        terms = [term]
        for n in range(1, 10):
            term *= -x * x / ((2 * n) * (2 * n + 3))
            terms.append(term)
        return fsum(terms)
    return 3 * (sin(x) - x * cos(x)) / x**3


def finite_overlap(x, cells):
    """Positive normalized marginal cells with their exact conditional mean positions."""
    if cells < 1:
        raise ValueError("The region needs at least one cell")
    h = 1 / cells
    terms = []
    for i in range(cells):
        middle = (i + 0.5) * h
        density = 1 - middle**2 - h * h / 12
        centroid = middle - middle * h * h / (6 * density)
        terms.append(1.5 * h * density * cos(x * centroid))
    return fsum(terms), x * x / (8 * cells**2)


def momentum(energy):
    return sqrt(2 * energy / readout.HARTREE_EV)


def charge_overlap(run, k):
    target = run["target"]
    return fsum(
        w * readout.spherical_bessel(0, k * r)
        for w, r in zip(target["overlaps"][0], target["edge"], strict=True)
    )


def charge_angle(run, alpha100, energy):
    return (
        alpha100
        * (charge_overlap(run, momentum(energy)) / charge_overlap(run, momentum(100)))
        ** 2
    )


def _moment(power, width):
    """Integral of t**power exp(-width*t) on [0,1] for width <= 1/2."""
    term = 1 / (power + 1)
    terms = [term]
    for n in range(1, 24):
        term *= -width * (power + n) / (n * (power + n + 1))
        terms.append(term)
    return fsum(terms)


def orbital_overlap(k, radius):
    """Overlap of a uniform intermediate mode with the 1s wave in a finite ball."""
    if radius <= 0:
        raise ValueError("The material region must have positive radius")
    if k == 0:
        return 1.0
    z = 1 - 1j * k
    # For small balls use the entire moment series to avoid subtracting near-equal numbers.
    if abs(z) * radius < 0.5:
        coefficient = 1.0
        terms = [_moment(2, radius)]
        for n in range(1, 9):
            coefficient *= -((k * radius) ** 2) / ((2 * n) * (2 * n + 1))
            terms.append(coefficient * _moment(2 + 2 * n, radius))
        return fsum(terms) / terms[0]
    denominator = (
        radius**3 * _moment(2, radius)
        if radius < 0.5
        else 2 - (radius**2 + 2 * radius + 2) * exp(-radius)
    )
    integral = (1 - (1 + z * radius) * cmath.exp(-z * radius)) / z**2
    return integral.imag / (k * denominator)


def orbital_cells(k, radius, count):
    """Use one mass-centroid sample per radial shell and bound its quadrature error."""
    if radius <= 0 or count < 1 or radius / count > 0.5:
        raise ValueError(
            "Use a positive radius and shell widths of at most half a Bohr"
        )
    h = radius / count
    m0, m1, m2, m3 = [_moment(n, h) for n in range(4)]
    weights, terms = [], []
    for i in range(count):
        r = i * h
        mass = r * r * m0 + 2 * r * h * m1 + h * h * m2
        centre = r + h * (r * r * m1 + 2 * r * h * m2 + h * h * m3) / mass
        w = h * exp(-r) * mass
        weights.append(w)
        terms.append(w * readout.spherical_bessel(0, k * centre))
    return fsum(terms) / fsum(weights), k * k * h * h / 24


def orbital_angle(run, alpha100, energy):
    radius = run["settings"]["inner"]
    return (
        alpha100
        * (
            orbital_overlap(momentum(energy), radius)
            / orbital_overlap(momentum(100), radius)
        )
        ** 2
    )


@dataclass(frozen=True)
class Ball:
    radius: float
    strength: float
    alpha100: float
    alpha54: float

    def angle(self, energy):
        return self.strength * overlap(momentum(energy) * self.radius) ** 2


FIRST_ZERO = transfer._bisect(overlap, pi, 1.5 * pi)


def from_anchors(alpha100, alpha54):
    if not 0 <= alpha100 <= alpha54 or alpha54 <= 0:
        raise ValueError("The first lobe requires a larger positive return at 54.4 eV")
    ratio = sqrt(alpha100 / alpha54)
    q = sqrt(54.4 / 100)
    if alpha100 == 0:
        x = FIRST_ZERO
    elif ratio == 1:
        x = 0
    else:
        x = transfer._bisect(
            lambda v: overlap(v) - ratio * overlap(q * v), 0, FIRST_ZERO
        )
    return Ball(x / momentum(100), alpha54 / overlap(q * x) ** 2, alpha100, alpha54)


@cache
def calibration_roots(path=transfer.TARGET):
    run = readout.archive(path)
    modes = transfer.directions(run)
    roots = []
    pixels = records.rows(mixture.HERE / "mixture_pixels.csv")
    for row, mark in zip(mixture.measurements(), pixels, strict=True):
        curve = transfer.curve(run, 100, row["angle_deg"], "excitation", modes)
        x, y = int(mark["x"]), int(mark["center_y"])
        roots.append(
            dict(
                angle_deg=row["angle_deg"],
                pixel_lower=curve.inverse(mixture.cross_section(x, y + 2)),
                pixel_upper=curve.inverse(mixture.cross_section(x, y - 2)),
                **{k: curve.inverse(row[k]) for k in ("lower", "observed", "upper")}
            )
        )
    return roots


@cache
def anchors():
    roots = calibration_roots()
    return (
        [median(r[k] for r in roots) for k in ("lower", "observed", "upper")],
        transfer.calibrate()["alpha54"],
    )


@cache
def fit():
    a, b = anchors()
    return from_anchors(a[1], b[1])
