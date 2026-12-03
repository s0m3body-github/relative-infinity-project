"""Audit all faces of the coarse and midpoint stars with exact Gram determinants."""
from fractions import Fraction as F
from itertools import combinations

from gravity.static_fields.finite_gravity import rational
from gravity.field_equations.hajduch import solve_edge


def star_cells(split):
    outside = ("X0", "X1", "X2", "X3")
    tips = (("A", "P"), ("P", "B")) if split else (("A", "B"),)
    return [tip + ring for tip in tips for ring in combinations(outside, 3)]


def face_determinant(face, q, side, outer):
    """Signed determinant of edge-vector inner products in signature (−,+,+,+)."""
    q, side, outer = map(rational, (q, side, outer))

    def interval(i, j):
        if i == j:
            return F(0)
        if i == "P" or j == "P":
            other = j if i == "P" else i
            return q / 4 if other in ("A", "B") else side - q / 4
        if i.startswith("X") and j.startswith("X"):
            return outer
        if i in ("A", "B") and j in ("A", "B"):
            return q
        return side

    origin, *vertices = face
    matrix = [[(interval(origin, i) + interval(origin, j) - interval(i, j)) / 2
               for j in vertices] for i in vertices]
    # Row elimination with pivoting also handles null faces with nonzero edges.
    determinant = F(1)
    for i in range(len(vertices)):
        pivot = next((k for k in range(i, len(matrix)) if matrix[k][i]), None)
        if pivot is None:
            return F(0)
        if pivot != i:
            matrix[pivot], matrix[i] = matrix[i], matrix[pivot]
            determinant = -determinant
        diagonal = matrix[i][i]
        determinant *= diagonal
        for row in matrix[i+1:]:
            multiplier = row[i] / diagonal
            for j in range(i+1, len(vertices)):
                row[j] -= multiplier * matrix[i][j]
    return determinant


def determinant_range(face, q_low, q_high, side, outer):
    # Choose an anchor away from P in a split simplex, or away from A in an
    # unsplit simplex. Only one row and column can then depend on q, affinely.
    # The determinant is anchor-independent and is at most quadratic in q.
    constant = face_determinant(face, F(0), side, outer)
    plus = face_determinant(face, F(1), side, outer)
    minus = face_determinant(face, F(-1), side, outer)
    linear = (plus - minus) / 2
    quadratic = (plus + minus) / 2 - constant
    probes = [q_low, q_high]
    if quadratic:
        vertex = -linear / (2 * quadratic)
        if q_low < vertex < q_high:
            probes.append(vertex)
    values = [constant + q * (linear + q * quadratic) for q in probes]
    return min(values), max(values)


def audit_faces(q_interval, side, outer, split=False):
    """Return face count, potentially null faces, and cells of invalid signature."""
    low, high = map(rational, q_interval)
    side, outer = map(rational, (side, outer))
    if low > high:
        raise ValueError("Give the signed squared interval in increasing order.")
    cells = star_cells(split)
    faces = {tuple(sorted(face)) for cell in cells for size in range(2, 6)
             for face in combinations(cell, size)}
    null, invalid_cells = [], []
    for face in sorted(faces):
        lower, upper = determinant_range(face, low, high, side, outer)
        if lower <= 0 <= upper:
            null.append(face)
        if len(face) == 5:
            # Every cell contains a positive-definite outer equilateral triangle.
            # Its two positive directions and a negative full determinant force
            # three positive directions and exactly one negative direction.
            if outer <= 0 or upper >= 0:
                invalid_cells.append(face)
    return len(faces), null, invalid_cells


if __name__ == "__main__":
    # At b=2 the boundary defect is independent of the source and of q.
    for split in (False, True):
        total, null, invalid = audit_faces(("-4.35", -4), 2, 8, split)
        expected = {(tip, *pair) for tip in ("A", "B")
                    for pair in combinations(("X0", "X1", "X2", "X3"), 2)}
        assert set(null) == expected and not invalid
        print(f"Original {'split' if split else 'coarse'}, q from -4.35 to -4: "
              f"{len(null)} null tip triangles among {total} unique faces and cells")
    triangle = ("A", "X0", "X1")
    assert face_determinant(triangle, -4, 2, 8) == 0
    assert face_determinant(triangle, -2, "2.5", 8) == 4
    assert face_determinant(("A", "X0", "X1", "X2"), -2, "8/3", 8) == 0
    for law in ("Hajduch", "Regge"):
        for mass in ("0", "0.05"):
            bracket = solve_edge("2.5", 8, mass, "1e-8", law)
            for split in (False, True):
                total, null, invalid = audit_faces(bracket, "2.5", 8, split)
                assert not null and not invalid, (law, mass, null, invalid)
                print(f"{law}, mass {mass}, {'split' if split else 'coarse'}: "
                      f"all {total} faces and cells regular throughout root bracket")
