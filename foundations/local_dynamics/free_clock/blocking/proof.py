"""Reproduce the finite clock, calibration and approximation certificates."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
from fractions import Fraction as Q
from math import ceil
from pathlib import Path

from .certificate import clock, coefficients, finite_bound, lambda_slope
from .finite_roots import verify
from .interval import I, PI, SCALE, angle, box, point
from . import readout

CAL = ("0.12867", "0.12868")
EMPTY = point("8.25").sqrt()
LOAD = Q(1, 25)


def slope_task(args):
    mu, left, right = args
    return lambda_slope(box(left, right), mu, 384)


def family_task(i):
    intervals = 64
    t = Q(i, intervals)
    lam = box(*CAL)
    mu = t / 25
    value = clock(lam, mu, 192)
    error = (value - (EMPTY + readout.clock_shift(mu))).absmax()
    if i == intervals:
        return value, error, Q(0), Q(0)
    band = box(mu, Q(i + 1, intervals * 25))
    _, curvature = clock(lam, band, 64, mass_curvature=True)
    interpolation = (curvature + Q(1, 40)).absmax() / (8 * intervals**2)
    slope = max(
        lambda_slope(box(Q(25 + j, 200), Q(26 + j, 200)), band, 96).absmax()
        for j in range(2)
    )
    return value, error, interpolation, slope


def transparent(lam):
    # H increases on this bracket. Bisect once at each end of the calibration.
    roots = []
    for coeff in (I(lam.lo, lam.lo), I(lam.hi, lam.hi)):
        lower, upper = Q(3), Q(31, 10)
        _, _, hp = coefficients(box(lower, upper), coeff)
        assert hp.lo > 0
        assert coefficients(point(lower), coeff)[0].hi < 0
        assert coefficients(point(upper), coeff)[0].lo > 0
        for _ in range(50):
            mid = (lower + upper) / 2
            val = coefficients(point(mid), coeff)[0]
            if val.hi < 0:
                lower = mid
            elif val.lo > 0:
                upper = mid
            else:
                break
        roots.append(box(lower, upper))
    s = box(*roots)
    mu = 2 * angle(s) / (3 * PI * s.sqrt())
    return dict(
        shape=s.strings(),
        mass_length=mu.strings(),
        clock=(2 * (s - 1).sqrt()).strings(),
    )


def build(jobs):
    direct = Path(__file__).with_name("results") / "direct.json"
    witnesses = json.loads(direct.read_text(), parse_float=Decimal)
    roots = [verify(r) for r in witnesses if r["layers"] in (4, 8)]
    left, right = (clock(point(lam), 0, 1024) for lam in CAL)
    assert left.hi < EMPTY.lo and EMPTY.hi < right.lo
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        slices = [
            (mu, Q(125 + i, 1000), Q(126 + i, 1000))
            for mu in (0, LOAD)
            for i in range(10)
        ]
        slopes = list(pool.map(slope_task, slices))
        values = list(pool.map(family_task, range(65)))
    empty_slope = I(min(s.lo for s in slopes[:10]), max(s.hi for s in slopes[:10]))
    load_slope = I(min(s.lo for s in slopes[10:]), max(s.hi for s in slopes[10:]))
    assert empty_slope.lo > 0 and load_slope.lo > 0
    loaded = box(*(clock(point(lam), LOAD, 1024) for lam in CAL))
    fixed = [finite_bound(mu) for mu in (0, LOAD)]
    matched = ceil(fixed[1] + fixed[0] * load_slope.absmax() / Q(empty_slope.lo, SCALE))
    maximum = max(max(a[1], b[1]) + a[2] for a, b in zip(values, values[1:]))
    family_slope = max(row[3] for row in values)
    family_fixed = [finite_bound(box(Q(i, 200), Q(i + 1, 200))) for i in range(8)]
    family_matched = ceil(
        max(family_fixed) + fixed[0] * family_slope / Q(empty_slope.lo, SCALE)
    )
    # An affine rule must satisfy the midpoint identity, with up to 2E on its two sides.
    midpoint = values[32][0]
    affine = (midpoint - (EMPTY + loaded) / 2) / 2
    assert maximum <= readout.ERROR and affine.lo > point("0.0015").hi
    assert family_matched <= readout.EDGE_FACTOR
    assert list(readout.EMPTY) == [Q(x) for x in EMPTY.strings()]
    return dict(
        finite_roots=roots,
        lambda_bracket=CAL,
        calibration_clock_at_ends=[left.strings(), right.strings()],
        empty_clock=EMPTY.strings(),
        loaded_clock=loaded.strings(),
        loaded_shift=(loaded - EMPTY).strings(),
        empty_lambda_derivative=empty_slope.strings(6),
        loaded_lambda_derivative=load_slope.strings(6),
        fixed_lambda_error_per_max_edge=fixed,
        calibrated_error_per_max_edge=matched,
        transparent=transparent(box(*CAL)),
        mass_family=dict(
            normalized_mass="t = 25 mu, 0 <= t <= 1",
            approximation="sqrt(33/4) + t (4 - 5t) / 400",
            panels=64,
            endpoint_panels=192,
            curvature_panels=64,
            largest_node_error=point(max(a[1] for a in values)).strings(9)[1],
            uniform_error=point(maximum).strings(9)[1],
            mid_mass_clock=midpoint.strings(),
            affine_error_at_least=affine.strings(9)[0],
            flat_fixed_error_by_mass_band=family_fixed,
            lambda_slope_abs=point(family_slope).strings(6)[1],
            calibrated_flat_error_per_max_edge=family_matched,
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=2)
    args = parser.parse_args()
    print(json.dumps(build(args.jobs), indent=2))
