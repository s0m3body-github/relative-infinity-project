"""Exact local polytope on the four promised settings, averaged over permutations."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, prod


def orbit(table):
    x, y = table[::2], table[1::2]
    return (1, sum(x), sum(y), sum(a*b for a, b in combinations(x, 2)),
            sum(a*b for i, a in enumerate(x) for j, b in enumerate(y) if i != j),
            sum(a*b for a, b in combinations(y, 2)), prod(x),
            sum(x[i]*y[(i+1) % 3]*y[(i+2) % 3] for i in range(3)))


TABLES = tuple(product((-1, 1), repeat=6))
POINTS = sorted(set(map(orbit, TABLES)))


def point(s, d):
    return (1, 3*s, 3*s, 3*s*s, 6*s*s, 3*s*s, s**3+d, 3*(s**3-d))


def bound(n):
    """Signed slack c0 + c1 s + c2 s² + c3 s³ + c4 d."""
    a, b, c, e, f, g, j, k = n
    return (a, 3*(b+c), 3*(e+2*f+g), j+3*k, j-3*k)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def primitive(row):
    scale = gcd(*row) or 1
    return tuple(x//scale for x in row)


def supporting(indices):
    """Integer elimination of seven homogeneous rows, right kernel of rank seven."""
    rows = [POINTS[i] for i in indices]
    pivots = []
    for j in range(8):
        if not rows:
            break
        pivot = next((r for r in rows if r[j]), None)
        if pivot is None:
            continue
        rows.remove(pivot)
        pivots.append((j, pivot))
        rows = [primitive([pivot[j]*a-r[j]*b for a, b in zip(r, pivot)]) if r[j] else r
                for r in rows]
    if len(pivots) < 7:
        return None
    normal = [1]*8
    for j, row in reversed(pivots):
        other = dot(row, normal)-row[j]*normal[j]
        normal = [row[j]*x for x in normal]
        normal[j] = -other
    n = primitive(normal)
    values = [dot(p, n) for p in POINTS]
    if min(values) < 0 < max(values):
        return ()
    if max(values) == min(values):
        raise ValueError("dimension below seven")
    return n if max(values) else tuple(-x for x in n)


def exact_solution(columns, target):
    """Reconstruct a basic solution by rational elimination. Reject a bad support."""
    rows = [list(map(F, r)) for r in zip(*columns, target)]
    for k in range(len(columns)):
        i = next(i for i in range(k, len(rows)) if rows[i][k])
        rows[k], rows[i] = rows[i], rows[k]
        rows[k] = [x/rows[k][k] for x in rows[k]]
        for j, r in enumerate(rows):
            if k != j:
                rows[j] = [x-r[k]*y for x, y in zip(r, rows[k])]
    solution = [r[-1] for r in rows[:len(columns)]]
    if any(v < 0 for v in solution) or any(dot(r, solution) != t
                                        for r, t in zip(zip(*columns), target)):
        raise ValueError("invalid exact combination")
    return solution


def local_certificate(s, d=None):
    """Request a mixture for fixed d, or maximize d. Floating search only proposes a basis."""
    from scipy.optimize import linprog
    target = point(s, 0 if d is None else d)
    columns = POINTS.copy()
    objective = [0]*len(columns)
    if d is None:
        columns.append((0, 0, 0, 0, 0, 0, -1, 3))
        objective.append(-1)
    result = linprog(objective, A_eq=list(zip(*columns)), b_eq=list(map(float, target)),
                     method="highs-ds", options={"primal_feasibility_tolerance": 1e-10,
                                                 "dual_feasibility_tolerance": 1e-10})
    if not result.success:
        if result.status == 2 and d is not None:
            return {}
        raise ValueError(result.message)
    basis = [i for i, weight in enumerate(result.x) if weight > 1e-11]
    return dict(zip(basis, exact_solution([columns[i] for i in basis], target)))
