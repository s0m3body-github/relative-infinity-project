"""Linear responses of hydrogen gaps and of the 1s contact density in reduced atomic units."""

from fractions import Fraction as F
from math import factorial

from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval
from gravity.quantum_exchange.hydrogen_source.atom import radial

from ..dynamics import short_range


def spectrum(inverse_range):
    b = F(inverse_range)
    if b <= 0:
        raise ValueError("A binding perturbation must decay at large separation")
    one, two, six = [short_range(level, 1 / b) for level in ((1, 0), (2, 0), (6, 1))]
    first = (two - one) * F(8, 3)
    second = 9 * (six - two)
    threshold = -2 * one
    return {
        "one_s": one,
        "two_s": two,
        "six_p": six,
        "optical_12": first,
        "optical_26": second,
        "ionization": threshold,
        "measured_fraction": F(35, 36),
        "weight": (threshold - first) / (second - first),
    }


def hyperfine_parts(b):
    m = F(2) + b
    w = F(8) / m**3
    return -w * (m / 2 + 2 - 6 / m), -2 * w, m / 2


def hyperfine_interval(b):
    constant, coefficient, argument = hyperfine_parts(F(b))
    bounds = log_interval(argument, F(1, 10**24))
    return constant + coefficient * bounds["high"], constant + coefficient * bounds[
        "low"
    ]


def product(a, b):
    result = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] += x * y
    return result


def common_numerator(level, denominators=None):
    """Coefficients of w_nl times a positive common denominator at b=2+x."""
    if denominators is None:
        denominators = {1: 3, 2: 5, 6: 13}
    n, _ = level
    polynomial, normalization = radial(level)
    coefficients = [F(0)] * (1 + sum(denominators.values()))
    for k, value in enumerate(product(polynomial, polynomial)):
        if not value:
            continue
        numerator = [normalization * value * factorial(k + 2)]
        for state, power in denominators.items():
            shift = 2 + F(2, state)
            for _ in range(power - (k + 3 if state == n else 0)):
                numerator = product(numerator, [shift, F(1)])
        for j, term in enumerate(numerator):
            coefficients[j] += term
    return coefficients


def cone_certificate():
    lower = spectrum(F(2))["weight"]
    upper = F(8, 29)
    positive = []
    counts = [0, 0, 0]
    for a, b, c in zip(
        *(common_numerator(l) for l in ((1, 0), (2, 0), (6, 1))), strict=True
    ):
        first = (b - a) * F(8, 3)
        denominator = 9 * (c - b) - first
        numerator = -2 * a - first
        for i, k in enumerate(
            (
                denominator,
                numerator - lower * denominator,
                upper * denominator - numerator,
            )
        ):
            if k:
                counts[i] += 1
                positive.append(k)
            assert k >= 0
    assert min(counts) > 0
    return {
        "lower_weight": lower,
        "upper_weight": upper,
        "positive_coefficients": positive,
        "coefficient_counts": counts,
    }


def determinant(matrix):
    rows = [list(r) for r in matrix]
    result = F(1)
    for i in range(len(rows)):
        pivot = next((k for k in range(i, len(rows)) if rows[k][i]), None)
        if pivot is None:
            return F(0)
        if pivot != i:
            rows[i], rows[pivot] = rows[pivot], rows[i]
            result = -result
        diagonal = rows[i][i]
        result *= diagonal
        for k in range(i + 1, len(rows)):
            ratio = rows[k][i] / diagonal
            for j in range(i + 1, len(rows)):
                rows[k][j] -= ratio * rows[i][j]
    return result


def normalized_null(rows):
    size = len(rows) + 1
    cofactors = [
        (-1) ** i * determinant([r[:i] + r[i + 1 :] for r in rows]) for i in range(size)
    ]
    norm = sum(abs(x) for x in cofactors)
    if not norm:
        raise ValueError("Selected inverse ranges do not give independent constraints")
    return [v / norm for v in cofactors]


def equal_shifts(levels):
    """Concrete signed mixture with the same shift of every listed hydrogen level."""
    size = len(levels)
    bs = [2 + F(2 * i, size + 1) for i in range(1, size + 1)]
    matrix = [[short_range(level, 1 / b) for b in bs] for level in levels]
    differences = [
        [a - b for a, b in zip(row, matrix[0], strict=True)] for row in matrix[1:]
    ]
    weights = normalized_null(differences)
    shifts = [sum(x * y for x, y in zip(row, weights, strict=True)) for row in matrix]
    return {"inverse_ranges": bs, "weights": weights, "level_shifts": shifts}


def blind_profile():
    """A signed radial interaction invisible to both optical slopes and to Fermi hyperfine."""
    shape = [2 * F(3, 2) ** i - 2 for i in range(2, 7)]
    response = [spectrum(b) for b in shape]
    rows = [[r[key] for r in response] for key in ("optical_12", "optical_26")]
    parts = [hyperfine_parts(b) for b in shape]
    rows.extend([[r[0] for r in parts], [i * r[1] for i, r in enumerate(parts, 2)]])
    weights = normalized_null(rows)

    def average(values):
        return sum(x * y for x, y in zip(weights, values, strict=True))

    return {
        "inverse_ranges": shape,
        "weights": weights,
        "optical_12": average(rows[0]),
        "optical_26": average(rows[1]),
        "maser_rational": average(rows[2]),
        "maser_log": average(rows[3]),
        "ionization": average(r["ionization"] for r in response),
    }


def scalar_slopes(kappa=F(0), strength=F(0), b=F(4)):
    """Proper frequency anomalies for a common electric strength and a radial perturbation.

    The contact magnetic coefficient has the same electric-strength factor and fixed
    particle moments here. The optical-only transfer does not require that condition.
    """
    s = spectrum(b)
    low, high = hyperfine_interval(b)
    return {
        "optical_12": 2 * kappa + strength * s["optical_12"],
        "optical_26": 2 * kappa + strength * s["optical_26"],
        "ionization": 2 * kappa + strength * s["ionization"],
        "maser": 4 * kappa + strength * (low + high) / 2,
    }


def blind_rydberg(n):
    """High-n response interval over every fixed-n Stark mixture with |m|=1."""
    if n < 3:
        raise ValueError("The upper state must be above 2S")
    profile = blind_profile()

    def expectation(level):
        return sum(
            c * short_range(level, 1 / b)
            for c, b in zip(profile["weights"], profile["inverse_ranges"], strict=True)
        )

    gap = F(1, 8) - F(1, 2 * n * n)
    initial = expectation((2, 0))
    slopes = [(expectation((n, l)) - initial) / gap for l in range(1, n)]
    return {
        "lower": min(slopes),
        "upper": max(slopes),
        "lower_ratio": min(slopes) / profile["ionization"],
        "upper_ratio": max(slopes) / profile["ionization"],
    }


def signed_envelope(b):
    """Cauchy–Schwarz bound for every |W(r)| <= A exp(-b r), optimized over the transfer weight."""
    from gravity.quantum_exchange.hydrogen_source.atom import moment
    from gravity.static_fields.compare_static_gravity import root_bounds

    b = F(b)
    if b <= 0:
        raise ValueError("A positive inverse range is required")
    levels = ((1, 0), (2, 0), (6, 1))
    orbitals = [radial(level) for level in levels]
    squares = [product(p, p) for p, _ in orbitals]
    norms = [n for _, n in orbitals]
    gram = [
        [
            norms[i]
            * norms[j]
            * moment(squares[i], squares[j], 2, b + F(2, ni) + F(2, nj))
            for j, (nj, _) in enumerate(levels)
        ]
        for i, (ni, _) in enumerate(levels)
    ]

    def dot(left, right):
        return sum(
            x * g * y
            for x, row in zip(left, gram, strict=True)
            for g, y in zip(row, right, strict=True)
        )

    intercept = [F(2, 3), F(-8, 3), F(0)]
    slope = [F(-8, 3), F(35, 3), F(-9)]
    weight = -dot(intercept, slope) / dot(slope, slope)
    kernel = [a + weight * m for a, m in zip(intercept, slope, strict=True)]
    squared = 2 * dot(kernel, kernel) / b**3
    lo, hi = root_bounds(squared, 10**18)
    return {"weight": weight, "radius_squared": squared, "lower": lo, "upper": hi}
