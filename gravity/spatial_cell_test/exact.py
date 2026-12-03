"""Rational certificates for the original update and the spatial cube replacement."""

from collections import defaultdict
from itertools import pairwise, product
from math import gcd

import numpy as np
from flint import fmpq, nmod_poly
from flint import fmpq_mat as Mat
from flint import fmpq_poly as Poly

from gravity.vacuum_wave.certificate import certify, exact_cells, matrix, null, pick
from gravity.vacuum_wave.mesh import CROSS, PAIRS, SPATIAL, Patch, basis_rows

from .cell import BOUNDARY, KEEP, VERTICES, twice_weight


def no_invariant_subspace(tilt):
    coefficients = [fmpq(v) for v in certify(tilt)["charpoly_ascending"]]
    prime = {1: 53, -1: 11}[tilt]
    residues = [int(c.p) * pow(int(c.q), -1, prime) % prime for c in coefficients]
    f = nmod_poly(residues, prime)
    x = nmod_poly([0, 1], prime)
    tests = {}
    for power in (2, 3):
        common = f.gcd(x.pow_mod(prime**power, f) - x)
        assert common.degree() == 0
        tests[str(power)] = str(common)
    assert x.pow_mod(prime**6, f) == x
    return {
        "tilt": tilt,
        "prime": prime,
        "reduced_coefficients_ascending": residues,
        "gcd_degrees_2_and_3": tests,
        "frobenius_power_six": "x",
    }


def pivots(a):
    reduced, rank = a.rref()
    return [next(j for j in range(a.ncols()) if reduced[i, j]) for i in range(rank)]


def rigidity():
    edges = BOUNDARY + [(0, 7)]
    R = Mat(len(edges), 24)
    for e, (i, j) in enumerate(edges):
        for k, v in enumerate(VERTICES[j] - VERTICES[i]):
            R[e, 3 * j + k] = int(v)
            R[e, 3 * i + k] = -int(v)
    relation = Mat(1, 19, [twice_weight(i, j) for i, j in BOUNDARY] + [-2])
    assert relation * R == Mat(1, 24)
    assert pick(R, range(18), range(24)).rank() == 18 and R.rank() == 18
    return {"boundary_rank": 18, "full_rank": 18, "relations": 1}


def stencil(tilt, scale):
    patch = Patch(tilt, time_scale=scale)
    coefficients = defaultdict(lambda: fmpq(0))
    for cell, block, minimum in exact_cells(patch, tilt, scale):
        positions = [cell.vertices[a, 1:] for a, _ in PAIRS]
        for i, j in np.ndindex(10, 10):
            key = (
                int(cell.slots[i]),
                int(cell.slots[j]),
                tuple(positions[j] - positions[i]),
            )
            coefficients[key] += block[i, j]
    return {key: x for key, x in coefficients.items() if x}


class RootOrbit:
    """Rational regular representation of the Fourier phases of a power-of-two torus."""

    def __init__(self, grid, indices):
        divisor = gcd(grid, *indices)
        self.order = grid // divisor
        if self.order < 2 or grid & (grid - 1):
            raise ValueError("Use a nonconstant mode on a power-of-two grid.")
        self.d = self.order // 2
        self.indices = tuple(k // divisor for k in indices)

    def shift(self, vertex):
        return sum(a * int(b) for a, b in zip(self.indices, vertex)) % self.order

    def add(self, target, i, j, power, value):
        # Multiplication by t^power in Q[t]/(t^d+1) is a signed permutation.
        for k in range(self.d):
            flip, row = divmod((k + power) % self.order, self.d)
            target[self.d * i + row, self.d * j + k] += (-1 if flip else 1) * value


def exact_system(coefficients, tilt, scale, orbit, flat):
    d = orbit.d
    slab = Mat(22 * d, 22 * d)
    for (i, j, displacement), value in coefficients.items():
        orbit.add(slab, i, j, orbit.shift(displacement), value)
    assert slab == slab.transpose()
    g = Mat(22 * d, 8 * d)
    basis = matrix(basis_rows(tilt))
    for k in range(4):
        basis[0, k] *= fmpq(str(scale))
    for i, (m, top) in enumerate(
        [(m, 0) for m in SPATIAL + CROSS] + [(m, 1) for m in SPATIAL]
    ):
        bits = [(m >> j) & 1 for j in range(4)]
        vector = matrix([bits]) * basis
        end = int(top or m in CROSS)
        for j in range(4):
            v = 2 * vector[0, j] * (-1 if j == 0 else 1)
            orbit.add(g, i, 4 * top + j, 0, -v)
            orbit.add(g, i, 4 * end + j, orbit.shift(bits[1:]), v)
    if not flat:
        return slab, g
    E = Mat(22 * d, 20 * d)
    for j, i in enumerate(KEEP):
        orbit.add(E, i, j, 0, 1)
    for i, j in BOUNDARY:
        col = SPATIAL.index(2 * (j - i))
        val = fmpq(twice_weight(i, j), 2)
        for row, offset in ((6, 0), (21, 14)):
            orbit.add(E, row, offset + col, orbit.shift(VERTICES[i]), val)
    small = pick(g, [d * i + j for i in KEEP for j in range(d)], range(8 * d))
    assert E * small == g
    return E.transpose() * slab * E, small


def reduced_transfer(slab, gauge, d, flat):
    """Advance only a basis of constrained states, with algebraic pivot gauge fixing."""
    m = (6 if flat else 7) * d
    top = m + 8 * d
    size = top + m
    C = pick(slab, range(m, top), range(size))
    Grows = pivots(gauge.transpose())
    assert len(Grows) == 8 * d and C * gauge == Mat(8 * d, 8 * d)
    # A displacement of the old upper slice becomes a displacement of the new lower one.
    next_gauge = Mat(size, 8 * d)
    for i in range(size):
        for j in range(4 * d):
            next_gauge[i, 4 * d + j] = gauge[i, j]
    assert pick(slab, range(top, size), range(size)) * gauge + pick(
        slab, range(m), range(size)
    ) * next_gauge == Mat(m, 8 * d)
    assert pick(gauge, range(top, size), range(8 * d)) == pick(
        next_gauge, range(m), range(8 * d)
    )
    kept = sorted(set(range(size)) - set(Grows))
    freeC = pick(C, range(8 * d), kept)
    Zsmall = null(freeC)
    dimension = (4 if flat else 6) * d
    assert Zsmall.ncols() == dimension
    Z = Mat(size, dimension)
    for i, k in enumerate(kept):
        for j in range(dimension):
            Z[k, j] = Zsmall[i, j]
    # Independent state coordinates are identity rows in this kernel basis.
    constrained_pivots = set(pivots(freeC))
    read = [kept[i] for i in range(len(kept)) if i not in constrained_pivots]
    assert pick(Z, read, range(dimension)) == eye(dimension)
    bottom = pick(Z, range(top, size), range(dimension))
    rhs = -pick(slab, range(top), range(m)) * bottom
    previous = pick(slab, range(top, size), range(size)) * Z
    for i in range(m):
        for j in range(dimension):
            rhs[i, j] -= previous[i, j]
    A = pick(slab, range(top), range(m, size))
    V = pick(gauge, range(m, size), range(4 * d, 8 * d))
    assert A * V == Mat(top, 4 * d)
    fixed = pivots(V.transpose())
    kept_new = sorted(set(range(top)) - set(fixed))
    cols = pick(A, range(top), kept_new)
    rows = pivots(cols.transpose())
    assert len(rows) == len(kept_new) == top - 4 * d
    out = pick(cols, rows, range(len(kept_new))).solve(
        pick(rhs, rows, range(dimension))
    )
    assert cols * out == rhs
    state = Mat(size, dimension)
    for i in range(m):
        for j in range(dimension):
            state[i, j] = bottom[i, j]
    for i, k in enumerate(kept_new):
        for j in range(dimension):
            state[m + k, j] = out[i, j]
    assert C * state == Mat(8 * d, dimension)
    state -= gauge * pick(gauge, Grows, range(8 * d)).solve(
        pick(state, Grows, range(dimension))
    )
    Q = pick(state, read, range(dimension))
    assert Z * Q == state
    return Q


def eye(n):
    result = Mat(n, n)
    for i in range(n):
        result[i, i] = 1
    return result


def variations(chain, x):
    signs = [1 if v > 0 else -1 for f in chain if (v := f(x)) != 0]
    return sum(a != b for a, b in pairwise(signs))


def unit_test(Q):
    # Distinct roots of the minimal polynomial rule out Jordan growth.
    f = Q.minpoly()
    diagonalizable = f.gcd(f.derivative()).degree() == 0
    p = Q.charpoly()
    coeff = p.coeffs()
    assert coeff == coeff[::-1] and p.degree() % 2 == 0
    # p(lambda)/lambda^h as a polynomial in y=lambda+1/lambda.
    h = p.degree() // 2
    y = Poly([0, 1])
    a, b = Poly([2]), y
    g = Poly([coeff[h]])
    for j in range(1, h + 1):
        g += coeff[h + j] * b
        a, b = b, y * b - a
    distinct = g // g.gcd(g.derivative())
    # Realification includes conjugate sectors. Handle endpoint roots separately.
    endpoints = 0
    for end in (-2, 2):
        if distinct(end) == 0:
            distinct //= Poly([-end, 1])
            endpoints += 1
    count = 0
    if distinct.degree() > 0:
        chain = [distinct, distinct.derivative()]
        while True:
            r = -(chain[-2] % chain[-1])
            if not r:
                break
            chain.append(r)
        count = variations(chain, -2) - variations(chain, 2)
    all_unit = count == distinct.degree()
    return {
        "dimension": Q.nrows(),
        "minimal_degree": f.degree(),
        "squarefree_minimal": diagonalizable,
        "distinct_y_inside": count,
        "distinct_y_total": g.degree() - g.gcd(g.derivative()).degree(),
        "endpoints": endpoints,
        "all_unit": all_unit,
        "power_bounded": all_unit and diagonalizable,
    }


def orbits(grid):
    seen = {(0, 0, 0)}
    for k in product(range(grid), repeat=3):
        if k in seen:
            continue
        equiv = {tuple((u * j) % grid for j in k) for u in range(1, grid, 2)}
        seen.update(equiv)
        yield k, len(equiv)
    assert len(seen) == grid**3


def analyse_mode(coefficients, tilt, scale, grid, k, flat=True):
    orbit = RootOrbit(grid, k)
    S, G = exact_system(coefficients, tilt, scale, orbit, flat)
    return reduced_transfer(S, G, orbit.d, flat)
