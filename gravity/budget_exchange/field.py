"""Exact stationary long-wavelength response of the existing spatial-cell operator."""

import argparse
import csv
import json
from decimal import Decimal
from fractions import Fraction
from itertools import combinations, pairwise, permutations, product
from pathlib import Path

import numpy as np
from flint import fmpq as Q
from flint import fmpq_mat as Mat
from flint import fmpq_poly as Poly

from gravity.spatial_cell_test.cell import BOUNDARY, VERTICES, twice_weight
from gravity.spatial_cell_test.exact import stencil
from gravity.vacuum_wave.certificate import matrix, pick
from gravity.vacuum_wave.mesh import CROSS, SPATIAL, basis_rows

HERE = Path(__file__).resolve().parent
MASKS = SPATIAL[:6] + CROSS
COMP = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))
X = Poly([0, 1])


def face_load(tilt, axis):
    """Mean tangential metric on the stationary sheet, from its six tetrahedra."""
    tangent = [j for j in range(4) if j != axis]
    lattice = matrix(basis_rows(tilt))
    for j in range(4):
        lattice[0, j] /= 2
    ambient_metric = matrix(np.diag([-1, 1, 1, 1]))
    dual_norm = (lattice * ambient_metric * lattice.transpose()).inv()[axis, axis]
    assert dual_norm > 0 and abs(lattice.det()) == Q(1, 4)
    basis = pick(lattice, tangent, tangent)
    frame = basis.inv() * pick(lattice, tangent, range(4))
    induced = frame * ambient_metric * frame.transpose()
    rows = Mat(6, 14)
    for order in permutations(range(3)):
        vertices = np.vstack(
            (np.zeros(3, int), np.eye(3, dtype=int)[list(order)].cumsum(axis=0))
        )
        pairs = list(combinations(range(4), 2))
        masks = []
        linear = Mat(6, 6)
        for a, (i, j) in enumerate(pairs):
            bits = vertices[j] - vertices[i]
            v = matrix([bits]) * basis
            masks.append(int(bits @ (2 ** np.array(tangent))))
            for b, (k, l) in enumerate(COMP):
                linear[a, b] = v[0, k] * v[0, l] * (1 if k == l else 2)
        inv = linear.inv()
        for j, m in enumerate(masks):
            for i in range(6):
                rows[i, MASKS.index(m)] += inv[i, j] / 6
    return rows, induced, dual_norm


def lift(z, axis):
    out = Mat(22, 14)
    for i, m in enumerate(SPATIAL + CROSS + SPATIAL):
        if m != 14:
            out[i, MASKS.index(m)] = 1
        else:
            for a, b in BOUNDARY:
                out[i, MASKS.index(2 * (b - a))] += Q(twice_weight(a, b), 2) * z ** int(
                    VERTICES[a, axis - 1]
                )
    return out


def symbol_blocks(tilt, axis, load):
    coeff = stencil(tilt, Fraction(1, 2))
    blocks = {}
    for (i, j, delta), v in coeff.items():
        degree = int(delta[axis - 1])
        if degree not in blocks:
            blocks[degree] = Mat(22, 22)
        blocks[degree][i, j] += v
    assert set(blocks) == {-1, 0, 1}
    gauge = Mat(14, 4)
    for i, m in enumerate(MASKS):
        if m & (1 << axis):
            for j in range(4):
                gauge[i, j] = (m >> j) & 1
    fixed = [1 << axis] + [(1 << axis) | (1 << j) for j in range(4) if j != axis]
    kept = [i for i, m in enumerate(MASKS) if m not in fixed]
    assert pick(gauge, [MASKS.index(m) for m in fixed], range(4)).rank() == 4
    assert load * gauge == Mat(6, 4)

    # P(z) = z² S(z) has degree at most four. Check gauge for that entire symbol.
    def full(z):
        slab = sum((b * z**k for k, b in blocks.items()), Mat(22, 22))
        return lift(1 / z, axis).transpose() * slab * lift(z, axis) * z**2

    samples = [full(Q(n)) for n in range(2, 7)]
    assert all(v * gauge == Mat(14, 4) for v in samples)
    return [pick(v, kept, kept) for v in samples], kept, pick(full(Q(-1)), kept, kept)


def differences(values):
    levels = []
    while values:
        levels.append(values[0])
        values = [b - a for a, b in pairwise(values)]
    return levels


def interpolate(values):
    # Input sampled at z = 2,3,... ; output polynomial in x = z-1.
    result, basis = Poly([]), Poly([1])
    for j, value in enumerate(differences(values)):
        result += value * basis
        basis = basis * (X - (1 + j)) / (j + 1)
    return result


def expected(i, j, metric):
    a, b = COMP[i]
    c, d = COMP[j]
    return (
        metric[a, c] * metric[b, d]
        + metric[a, d] * metric[b, c]
        - metric[a, b] * metric[c, d]
    )


def derive(tilt, axis):
    load, metric, dual_norm = face_load(tilt, axis)
    blocks, kept, alternating = symbol_blocks(tilt, axis, load)
    load = pick(load, range(6), kept)
    # Exact extrapolation of the degree-four polynomial matrix using forward differences.
    seq = differences(blocks)
    determinants, adjugates = [], []
    for n in range(41):
        P = seq[0]
        for j in range(len(seq) - 1):
            seq[j] += seq[j + 1]
        det = P.det()
        assert det
        determinants.append(det)
        adjugates.append(det * load * P.solve(load.transpose()))
    D = interpolate(determinants)  # degree <= 4*10
    # mu=2-z-1/z=-x²/z, S=P/z². Multiply by -V4/2 to normalize.
    # The physical squared wave number also includes the squared norm of the layer covector.
    common = next(j for j in range(D.degree() + 1) if D[j])
    den = D // (X**common)
    norm = den[0]
    den /= norm
    nums = []
    for i, j in np.ndindex(6, 6):
        raw = interpolate([v[i, j] for v in adjugates])
        assert raw.degree() <= 36
        raw *= X**2 * (1 + X) * dual_norm / 8
        num, rem = divmod(raw, X**common)
        assert not rem
        num /= norm
        assert num[0] == expected(i, j, metric)
        nums.append(num)
    direct = -dual_norm / 2 * load * alternating.solve(load.transpose())
    assert all(
        nums[6 * i + j](-2) / den(-2) == direct[i, j] for i, j in np.ndindex(6, 6)
    )
    determinant_factor = den
    divisor = den
    for num in nums:
        divisor = divisor.gcd(num)
    den = den // divisor
    nums = [v // divisor for v in nums]
    norm = den[0]
    return den / norm, [v / norm for v in nums], common, determinant_factor, metric


def constant_margin(poly, delta):
    return abs(poly[0]) - sum(
        abs(poly[j]) * delta**j for j in range(1, poly.degree() + 1)
    )


def bounds(den, nums, delta, determinant_factor):
    lower = constant_margin(den, delta)
    if min(lower, constant_margin(determinant_factor, delta)) <= 0:
        return None
    errors = []
    for num in nums:
        diff = num - num[0] * den
        assert diff[0] == 0
        errors.append(
            sum(abs(diff[j]) * delta**j for j in range(1, diff.degree() + 1)) / lower
        )
    # theta²/mu lies in [1, 1/(1-delta²/4)] on the physical long-wave arc.
    return (max(errors) + max(abs(n[0]) for n in nums) * delta**2 / 4) / (
        1 - delta**2 / 4
    )


def run(out, tolerances):
    if any(tol <= 0 for tol in tolerances):
        raise ValueError("Absolute tolerances must be positive.")
    out.mkdir(parents=True, exist_ok=True)
    polys, rows = {}, []
    for tilt, axis in product((1, -1), (1, 2, 3)):
        den, nums, order, determinant_factor, metric = derive(tilt, axis)
        polys[f"{tilt}/{axis}"] = {
            "determinant_zero_order": order,
            "induced_metric": [[str(v) for v in row] for row in metric.table()],
            "denominator": [str(v) for v in den.coeffs()],
            "regular_determinant": [str(v) for v in determinant_factor.coeffs()],
            "numerators_row_major": [[str(v) for v in num.coeffs()] for num in nums],
        }
        for requested in tolerances:
            tol = Q(requested.numerator, requested.denominator)
            delta = Q(1)
            while (
                err := bounds(den, nums, delta, determinant_factor)
            ) is None or err > tol:
                delta /= 2
            rows.append(
                [
                    tilt,
                    axis,
                    tol,
                    delta,
                    err,
                    format(Decimal(int(err.p)) / Decimal(int(err.q)), ".9e"),
                ]
            )
    (out / "response_polynomials.json").write_text(json.dumps(polys, indent=2) + "\n")
    with (out / "response_bounds.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "tilt",
                "logical_normal_axis",
                "entry_tolerance",
                "max_abs_z_minus_one",
                "exact_upper",
                "decimal_upper_approx",
            ]
        )
        w.writerows(rows)
    for r in rows:
        print(*r[:4], r[-1])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "results")
    p.add_argument(
        "--tolerance",
        type=Fraction,
        action="append",
        help="positive absolute entry tolerance; may be repeated",
    )
    args = p.parse_args()
    run(
        args.out,
        args.tolerance or list(map(Fraction, ("1/100", "1/10000", "1/1000000"))),
    )
