"""Three moving charges in perimetric coordinates, with a variational J=0 basis."""

import argparse
import csv
from itertools import product
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh
from scipy.special import gammaln

from .constants import MASS_RATIO


def basis(level):
    """Nested radial shapes for the two nuclei, and two-centre electronic exponentials."""
    electronic = [(0.55, 0.55), (1, 0.05), (0.05, 1), (1.2, 0.35), (0.35, 1.2)]
    nuclear = [(24, 1.85), (38, 2.1), (26, 2.48)]
    if level >= 2:
        electronic += [
            (0.85, 0.85),
            (1.8, 0.08),
            (0.08, 1.8),
            (0.65, 0.12),
            (0.12, 0.65),
        ]
        nuclear += [(44, 1.65), (56, 1.94), (54, 2.31)]
    if level >= 3:
        electronic += [(2.6, 0.15), (0.15, 2.6), (1.35, 0.65), (0.65, 1.35)]
        nuclear += [(32, 1.50), (80, 2.05), (38, 2.75)]
    return [
        (a, b, round(k / r, 5), k) for (a, b), (k, r) in product(electronic, nuclear)
    ]


def matrices(trial, order=24):
    """Integrate R and the electronic radial coordinate analytically, then the remaining angle."""
    a, b, c, k = np.array(trial).T

    def pair(x):
        return x[:, None] + x[None, :]

    def cross(x, y):
        return np.outer(x, y) + np.outer(y, x)

    A, B, C, K = map(pair, (a, b, c, k))
    f = A + B
    S, V, Te, Tp, Td = [np.zeros_like(A) for _ in range(5)]
    nodes, weights = leggauss(order)
    for z, w in zip((nodes + 1) / 2, weights / 2, strict=True):
        g = C + A * z + B * (1 - z)
        amplitude = w * np.exp(gammaln(K + 5) - (K + 5) * np.log(g)) / f
        overlap = []
        cos_p = []
        cos_d = []
        for inv_r in range(3):
            ratio = g / (f * (K + 4 - inv_r))
            second = 2 * ratio * g / (f * (K + 3 - inv_r))
            t = z * (1 - z)
            overlap.append(amplitude * (second + ratio + t))
            cos_p.append(
                amplitude
                * ((2 * z - 1) * second + (z + (1 - z) * (2 * z - 1)) * ratio + t)
            )
            cos_d.append(
                amplitude
                * ((1 - 2 * z) * second + (1 - z + z * (1 - 2 * z)) * ratio + t)
            )
            if inv_r == 0:
                cos_e = amplitude * (second + ratio - t)
            if inv_r == 1:
                V += overlap[1] - amplitude * (2 * ratio + 1)
            amplitude = amplitude * g / (K + 4 - inv_r)
        S += overlap[0]
        nuc = (
            np.outer(c, c) * overlap[0]
            - cross(c, k) * overlap[1]
            + np.outer(k, k) * overlap[2]
        )
        Te += ((np.outer(a, a) + np.outer(b, b)) * overlap[0] + cross(a, b) * cos_e) / 2
        Tp += (
            np.outer(a, a) * overlap[0]
            + nuc
            + cross(a, c) * cos_p[0]
            - cross(a, k) * cos_p[1]
        ) / 2
        Td += (
            np.outer(b, b) * overlap[0]
            + nuc
            + cross(b, c) * cos_d[0]
            - cross(b, k) * cos_d[1]
        ) / 2
    return S, V, Te, Tp, Td


def solve(ion, level, order=24, cut=1e-11, coefficients_path=None):
    trial = basis(level)
    S, V, Te, Tp, Td = matrices(trial, order)
    masses = MASS_RATIO[ion]
    T = Te + Tp / float(masses[0]) + Td / float(masses[1])
    scale = 1 / np.sqrt(np.diag(S))
    weight, vectors = eigh(scale[:, None] * S * scale)
    keep = weight > cut * weight[-1]
    transform = scale[:, None] * vectors[:, keep] / np.sqrt(weight[keep])
    energy, states = eigh(transform.T @ (T + V) @ transform, subset_by_index=[0, 0])
    coefficients = transform @ states[:, 0]
    if coefficients_path is not None:
        with coefficients_path.open("w", newline="") as file:
            writer = csv.writer(file, lineterminator="\n")
            writer.writerow(("ep", "ed", "pd", "power", "coefficient"))
            # Fix the arbitrary eigenvector sign for repeatable rational witnesses.
            sign = np.sign(coefficients[np.argmax(abs(coefficients))])
            writer.writerows(
                (*state, format(sign * w, ".14g"))
                for state, w in zip(trial, coefficients, strict=True)
            )
    components = [float(coefficients @ op @ coefficients) for op in (S, Te, Tp, Td, V)]
    norm, te, tp, td, v = components
    kinetic = (te + tp / float(masses[0]) + td / float(masses[1])) / norm
    return {
        "ion": ion,
        "basis_size": len(trial),
        "rank": int(sum(keep)),
        "energy_hartree": float(energy[0]),
        "virial_hartree": 2 * kinetic + v / norm,
        "kinetic_e": te / norm,
        "kinetic_p_unit_mass": tp / norm,
        "kinetic_second_unit_mass": td / norm,
        "potential": v / norm,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    records = [
        solve(
            ion,
            level,
            coefficients_path=args.out.parent / (ion[:-1] + "_trial.csv")
            if level == 3
            else None,
        )
        for ion in MASS_RATIO
        for level in (1, 2, 3)
    ]
    with args.out.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=records[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
