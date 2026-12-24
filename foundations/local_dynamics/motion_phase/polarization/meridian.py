"""Predict one helicity on a meridian from five angular readings of that helicity."""

import cmath
import csv
from itertools import combinations, product
from math import atan2, hypot, pi, prod, sin, sqrt

from . import selection


def scan():
    with (selection.HERE / "scan_pixels.csv").open() as fp:
        rows = [r for r in csv.DictReader(fp) if r["cut"] == "right"]
    # Two sides of the x-z meridian are plotted at alpha=0 and alpha=pi.
    return [
        (
            pi
            * (430 - float(r["beta_px"]))
            / 350.5
            * (1 if float(r["alpha_px"]) < 800 else -1),
            6 + (1127 - float(r["component_px"])) / 55.4,
        )
        for r in rows
    ]


def volume(nodes):
    return prod(abs(sin((a - b) / 2)) for a, b in combinations(nodes, 2))


def weights(nodes, angle, reference=False):
    if reference:
        # Multiplying a degree-two Fourier series by z² gives a degree-four polynomial.
        zs = [cmath.exp(1j * t) for t in nodes]
        z = cmath.exp(1j * angle)
        return [
            (
                (u / z) ** 2
                * prod((z - v) / (u - v) for j, v in enumerate(zs) if j != i)
            ).real
            for i, u in enumerate(zs)
        ]
    return [
        prod(
            sin((angle - v) / 2) / sin((u - v) / 2)
            for j, v in enumerate(nodes)
            if j != i
        )
        for i, u in enumerate(nodes)
    ]


def power(factors, amplitudes):
    return sum(w * a * a for w, a in zip(factors, amplitudes, strict=True))


def target_setup(points, reference=False, nominal=False):
    selection_indices = max(
        combinations(range(len(points)), 5),
        key=lambda ix: volume([points[i][0] for i in ix]),
    )
    nodes, amps = zip(*(points[i] for i in selection_indices), strict=True)
    directions = [selection.bias(axis, calibrated=not nominal) for axis in ("z", "x")]
    factors = [weights(nodes, atan2(v[0], v[2]), reference) for v in directions]
    return selection_indices, amps, factors


def transfer(amps, factors, anchor):
    z, x = (power(f, amps) for f in factors)
    if z <= 0 or x < 0:
        raise ValueError(
            "Angular reconstruction has a nonphysical squared field at the comparison axis."
        )
    return anchor * sqrt(x / z)


def target(reference=False):
    points = scan()
    ix, amps, factors = target_setup(points, reference)
    refrow = next(r for r in selection.readings() if (r["axis"], r["q"]) == ("z", "-1"))
    anchor = float(refrow["effective_khz"])
    pred = transfer(amps, factors, anchor)
    # At fixed directions the ratio of squares is linear-fractional in independent
    # squared inputs. Check its extrema over the box at its vertices.
    corners = [
        transfer(
            [a + s / 55.4 for a, s in zip(amps, signs, strict=True)], factors, anchor
        )
        for signs in product((-1, 1), repeat=5)
    ]
    return pred, min(corners), max(corners)


def report():
    points = scan()
    ix, amps, factors = target_setup(points)
    nodes = [points[i][0] for i in ix]
    preds = [
        sqrt(power(weights(nodes, t), amps)) - a
        for j, (t, a) in enumerate(points)
        if j not in ix
    ]
    print("Calibration angles in degrees:", [round(v * 180 / pi, 2) for v in nodes])
    print(
        "Seven omitted components RMS and max absolute residual (µT):",
        hypot(*preds) / sqrt(len(preds)),
        max(map(abs, preds)),
    )
    print("S4 target central and one field-coordinate pixel range (kHz):", target())
    # Cauchy–Binet: determinant² weighting of the five-point interpolants gives
    # the ordinary unweighted least-squares squared-field estimate from all points.
    directions = [atan2(selection.bias(a)[0], selection.bias(a)[2]) for a in ("z", "x")]
    anchor = float(
        next(
            r["effective_khz"]
            for r in selection.readings()
            if (r["axis"], r["q"]) == ("z", "-1")
        )
    )
    fits = []
    for idx in combinations(range(len(points)), 5):
        ns, aa = zip(*(points[i] for i in idx), strict=True)
        v = volume(ns)
        wz, wx = [weights(ns, t) for t in directions]
        fits.append((v, power(wz, aa), power(wx, aa)))
    largest = max(v for v, z, x in fits)
    robust = [
        anchor * sqrt(x / z) for v, z, x in fits if v >= largest / 2 and z > 0 and x > 0
    ]
    print(
        "At least half maximum determinant, subsets and range:",
        len(robust),
        min(robust),
        max(robust),
    )
    print(
        "All twelve angular readings, least squares:",
        anchor
        * sqrt(sum(v * v * x for v, z, x in fits) / sum(v * v * z for v, z, x in fits)),
    )
    print(
        "Nominal S4 axes:",
        transfer(amps, target_setup(points, nominal=True)[2], anchor),
    )
    angle_sensitivity = []
    for signs in product((-1, 1), repeat=5):
        ns = [a + s * pi / 350.5 for a, s in zip(nodes, signs, strict=True)]
        angle_sensitivity.append(
            transfer(amps, [weights(ns, t) for t in directions], anchor)
        )
    print(
        "One-pixel angular corner sensitivity at fixed field readings:",
        min(angle_sensitivity),
        max(angle_sensitivity),
    )


if __name__ == "__main__":
    report()
