"""Distances per acoustic ruler for a specified flat, post-drag expansion history."""

from fractions import Fraction
from functools import lru_cache
from math import fsum, sqrt
from pathlib import Path
from typing import NamedTuple

from gravity.static_fields.compare_static_gravity import cube_root_bounds, root_bounds
from gravity.static_fields.finite_gravity import rational
from quantum.electron_current.field_analysis import dot, solve

HERE = Path(__file__).resolve().parent
LIGHT = Fraction("299792.458")  # km/s
CELLS = 1024
GRID = 10**14
LOCAL_RATE = 73.50
LOCAL_ERROR = 0.81


class Observation(NamedTuple):
    z: float
    kind: str
    value: float


def relative_flux(calibration, flow):
    """Ratio of apparent to geometrical flux after calibrating the candle."""
    calibration, flow = rational(calibration), rational(flow)
    if not (0 < calibration <= 1 and 0 <= flow <= 1):
        raise ValueError("A calibrated beam needs a positive reference transmission.")
    return flow / calibration


def required_flux(inferred_rate, geometric_rate):
    return (rational(inferred_rate) / rational(geometric_rate)) ** 2


def observations():
    prefix = "desi_gaussian_bao_ALL_GCcomb_"
    records = []
    for line in (HERE / (prefix + "mean.txt")).read_text().splitlines():
        if line.startswith("#"):
            continue
        z, value, quantity = line.split()
        records.append(
            Observation(float(z), quantity.removesuffix("_over_rs"), float(value))
        )
    cov = [
        list(map(float, line.split()))
        for line in (HERE / (prefix + "cov.txt")).read_text().splitlines()
    ]
    if len(cov) != len(records) or any(len(row) != len(records) for row in cov):
        raise ValueError(
            "The distance vector and covariance must have matching dimensions."
        )
    return records, cov


def calibration():
    """Use the archive's published posterior moments, in its named parameter order."""
    folder = HERE / "cmb_spa"
    order = [
        line.split()[0].rstrip("*")
        for line in (folder / "CLASS_MargeStats").read_text().splitlines()[3:]
        if line.strip()
    ]
    means = list(map(float, (folder / "CLASS_mean.txt").read_text().split()))
    cov = [
        list(map(float, line.split()))
        for line in (folder / "CLASS_Cov_Mat.txt").read_text().splitlines()
    ]
    if not len(order) == len(means) == len(cov) or any(
        len(row) != len(order) for row in cov
    ):
        raise ValueError("The microwave parameter names and moments must match.")
    indices = [order.index(name) for name in ("H0", "Omega_m", "rs_drag")]
    return [means[i] for i in indices], [[cov[i][j] for j in indices] for i in indices]


def radial_factor(z, matter, radiation=0.0):
    return 1 / sqrt(1 + matter * ((1 + z) ** 3 - 1) + radiation * ((1 + z) ** 4 - 1))


@lru_cache(maxsize=256)
def transverse_shape(z, matter, radiation=0.0):
    step = z / CELLS
    return step * fsum(
        radial_factor((i + 0.5) * step, matter, radiation) for i in range(CELLS)
    )


def distance(z, kind, rate, matter, ruler, radiation=0.0):
    scale = float(LIGHT) / (rate * ruler)
    if kind == "DH":
        return scale * radial_factor(z, matter, radiation)
    transverse = transverse_shape(z, matter, radiation)
    if kind == "DM":
        return scale * transverse
    if kind == "DV":
        return scale * (z * transverse**2 * radial_factor(z, matter, radiation)) ** (
            1 / 3
        )
    raise ValueError(f"Unknown acoustic distance {kind!r}.")


def inverse_root(z, matter):
    return root_bounds(1 / (1 + matter * ((1 + z) ** 3 - 1)), GRID)


def integral_bounds(z, matter, cells=CELLS):
    """Enclose the continuum integral and the effect of replacing it by finite midpoints."""
    z, matter = rational(z), rational(matter)
    if z < 0 or not 0 <= matter <= 1 or not isinstance(cells, int) or cells < 1:
        raise ValueError(
            "Use nonnegative redshift, matter in [0,1] and positive cell count."
        )
    step = z / cells
    low = high = 0
    for i in range(cells):
        left, right = inverse_root((2 * i + 1) * step / 2, matter)
        low += left
        high += right
    remainder = 27 * z**3 / (96 * cells**2)
    return max(0, step * low - remainder), step * high + remainder


def distance_bounds(z, kind, rate, matter, ruler, cells=CELLS):
    """Exact outward interval for a nominal prediction at decimal or rational inputs."""
    z, rate, matter, ruler = map(rational, (z, rate, matter, ruler))
    scale = LIGHT / (rate * ruler)
    rh = inverse_root(z, matter)
    if kind == "DH":
        return tuple(scale * x for x in rh)
    dm = integral_bounds(z, matter, cells)
    if kind == "DM":
        return tuple(scale * x for x in dm)
    if kind == "DV":
        return tuple(
            scale * cube_root_bounds(z * dm[i] ** 2 * rh[i], GRID)[i] for i in (0, 1)
        )
    raise ValueError(f"Unknown acoustic distance {kind!r}.")


def predictions(rows, parameters, radiation=0.0):
    return [distance(row.z, row.kind, *parameters, radiation) for row in rows]


def propagate(jacobian, covariance):
    transform = [[dot(row, column) for column in zip(*covariance)] for row in jacobian]
    return [[dot(row, other) for other in jacobian] for row in transform]


def shape_derivative(rows, parameters):
    rate, matter, ruler = parameters
    step = 1e-5
    plus = predictions(rows, (rate, matter + step, ruler))
    minus = predictions(rows, (rate, matter - step, ruler))
    return [(a - b) / (2 * step) for a, b in zip(plus, minus, strict=True)]


def squared_residual(residual, covariance):
    solution = solve(covariance, [[d] for d in residual])
    return dot(residual, [row[0] for row in solution])


def local_calibration(parameters, covariance):
    trial = [LOCAL_RATE, *parameters[1:]]
    cov = [
        [LOCAL_ERROR**2, 0.0, 0.0],
        [0.0, *covariance[1][1:]],
        [0.0, *covariance[2][1:]],
    ]
    return trial, cov
