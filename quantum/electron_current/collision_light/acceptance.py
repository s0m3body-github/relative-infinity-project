"""Sensitivity of the six frozen e-H ratios to a common circular detector aperture."""

import csv
import sys
from math import asin, cos, degrees, fsum, pi, radians, sin, sqrt

from quantum.electron_current.radiation import impact
from .readout import DATA, archive, intensities


def cone_ratio(cross_sections, angle, half_width, nodes):
    """Ratio of two integrated counts, for a uniform solid-angle acceptance cone."""
    if not 0 <= half_width < min(angle, 180-angle) or nodes < 1:
        raise ValueError("The cone must avoid the polar axes and have at least one node.")
    if half_width == 0:
        elastic, excited = cross_sections(angle)
        return elastic / excited
    axis, radius = radians(angle), radians(half_width)
    elastic_counts, excited_counts = [], []
    for i in range(nodes):
        t = pi*((i + .5)/nodes - .5)
        offset = radius*sin(t)
        theta = axis+offset
        # The azimuthal half-width at each polar angle follows from the spherical cosine rule.
        sin2 = (sin(radius/2)**2 - sin(offset/2)**2)/(sin(axis)*sin(theta))
        phi = 2*asin(sqrt(max(0, min(1, sin2))))
        weight = sin(theta)*phi*cos(t)
        elastic, excited = cross_sections(degrees(theta))
        elastic_counts.append(weight*elastic)
        excited_counts.append(weight*excited)
    return fsum(elastic_counts)/fsum(excited_counts)


def sensitivity():
    run = archive(DATA / "nominal.json")
    with (impact.HERE / "data/impact_ratios.csv").open(newline="") as stream:
        measured = list(csv.DictReader(stream))
    for row in measured:
        energy, angle = int(row["energy_eV"]), int(row["angle_deg"])
        obs, error = float(row["observed"]), float(row["quoted"])

        def cross_sections(theta):
            point = intensities(run, energy, theta)
            return point["elastic"], point["excitation"]

        point = cone_ratio(cross_sections, angle, 0, 1)
        for half in (0, 1, 2, 5):
            coarse = cone_ratio(cross_sections, angle, half, 48)
            fine = cone_ratio(cross_sections, angle, half, 96)
            yield dict(energy_eV=energy, angle_deg=angle, cone_half_width_deg=half, measured=obs,
                       quoted_error=error, published_reference_point=float(row["cco"]),
                       finite_ratio=fine, finite_minus_observed=fine-obs,
                       signed_quoted_errors=(fine-obs)/error, shift_from_point=fine-point,
                       quadrature_change=fine-coarse)


if __name__ == "__main__":
    results = list(sensitivity())
    writer = csv.DictWriter(sys.stdout, results[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
