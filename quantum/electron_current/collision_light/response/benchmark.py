"""Diagnose the 100 eV collision using published complex T matrices, Table III (1992)."""

from copy import deepcopy
from functools import cache
from math import hypot, pi, radians, cos, sqrt
from decimal import Decimal
from .. import angular, readout, records
from .experiment import HERE

LABELS = ("1s", "2s", "2p")


@cache
def entries(path=HERE / "partial_waves.csv"):
    results = {}
    for row in records.rows(path):
        key = (int(row["J"]), int(row["spin"]), row["target"], int(row["j"]))
        if key in results:
            raise ValueError(f"Duplicated partial wave {key}")
        results[key] = row
    return results


def published(row, scheme):
    coordinates = [Decimal(row[f"T{scheme}_{part}"]) for part in ("real", "imag")]
    # The precision is carried by each of the two printed decimal strings.
    half_units = [0.5 * 10 ** v.as_tuple().exponent for v in coordinates]
    return complex(*coordinates), hypot(*half_units)


def replace_low(run, scheme, labels, through=4, *, energy=100.0, first=0, table=None):
    """Diagnostic substitution; all direct Born terms and the higher waves are retained."""
    if (
        scheme not in ("70", "80")
        or not 0 <= first <= through <= 4
        or not set(labels) <= set(LABELS)
    ):
        raise ValueError(
            "Choose a published matrix, orbital labels and partial waves through J=0..4"
        )
    rows = entries() if table is None else table
    key = str(float(energy))
    partials = run["partials"][key].copy()
    output = dict(run, partials={**run["partials"], key: partials})
    ki = sqrt(2 * energy / readout.HARTREE_EV)
    energies = run["target"]["energies"]
    for J in range(first, through + 1):
        block = partials[str(J)] = deepcopy(partials[str(J)])
        for c in block["columns"]:
            a, j = c[:2]
            if LABELS[a] in labels:
                kf = sqrt(ki**2 + 2 * (energies[0] - energies[a]))
                for spin in (0, 1):
                    t, _ = published(rows[J, spin, LABELS[a], j], scheme)
                    scattering = -2j * pi * sqrt(ki * kf) * t
                    c[spin + 2] = [scattering.real, scattering.imag]
    return output


def rounding_interval(run, scheme, labels, through, angle):
    """Propagate half of the last printed unit per real and imaginary component."""
    amplitudes = readout.amplitudes(run, 100, angle)
    lower, upper = [0.0, 0.0], [0.0, 0.0]
    for (a, l, m), (speed, spins) in zip(
        ((0, 0, 0), (1, 0, 0), (2, 1, 0), (2, 1, 1)), amplitudes, strict=True
    ):
        sector = int(a > 0)
        for spin, z in enumerate(spins):
            error = 0.0
            for (J, s, label, j), row in entries().items():
                if (
                    s != spin
                    or J > through
                    or label != LABELS[a]
                    or label not in labels
                    or j < m
                ):
                    continue
                _, radius = published(row, scheme)
                # The factor sqrt(ki*kf) cancels between the S and amplitude normalizations.
                error += (
                    2
                    * pi
                    * sqrt(pi * (2 * J + 1))
                    * radius
                    * abs(angular.cg(l, m, j, -m, J))
                    * abs(angular.harmonic(j, -m, cos(radians(angle))))
                )
            factor = speed * readout.SPIN_WEIGHTS[spin] * (2 if m else 1)
            lower[sector] += factor * max(abs(z) - error, 0) ** 2
            upper[sector] += factor * (abs(z) + error) ** 2
    return lower[0] / upper[1], upper[0] / lower[1]


def comparisons(run, name):
    for scheme in ("70", "80"):
        trials = [(4, [label]) for label in LABELS] + [
            (j, list(LABELS)) for j in range(5)
        ]
        for through, labels in trials:
            hybrid = replace_low(run, scheme, labels, through)
            for angle in (30, 45, 60):
                p = readout.intensities(hybrid, 100, angle)
                old = readout.intensities(run, 100, angle)
                lo, hi = rounding_interval(hybrid, scheme, labels, through, angle)
                yield dict(
                    target=name,
                    published_channels=scheme,
                    J_max=through,
                    orbitals="+".join(labels),
                    angle_deg=angle,
                    original_ratio=old["ratio"],
                    mixed_ratio=p["ratio"],
                    change=p["ratio"] - old["ratio"],
                    mixed_elastic=p["elastic"],
                    mixed_excitation=p["excitation"],
                    print_precision_low=lo,
                    print_precision_high=hi,
                )
