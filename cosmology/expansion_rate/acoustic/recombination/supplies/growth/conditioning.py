"""Transfer a biased galaxy model between correlated, disjoint power-spectrum bins."""

import itertools
from math import sqrt

from quantum.electron_current.field_analysis import dot, solve


def product(matrix, vector):
    return [dot(row, vector) for row in matrix]


def inverse(matrix):
    return solve(
        matrix,
        [[float(i == j) for j in range(len(matrix))] for i in range(len(matrix))],
    )


def positive_roots(c):
    """Bracket every positive stationary point of the profiled quartic."""
    a, b, c2, d = c
    if d <= 0:
        if c2 or b <= 0:
            raise ValueError(
                "The training shapes do not identify a positive galaxy bias."
            )
        return [max(0.0, -a / b)]
    end = 1.0 + max(abs(x / d) for x in (a, b, c2))
    splits = [0.0, end]
    disc = c2 * c2 - 3 * d * b
    if disc >= 0:
        splits.extend(
            x
            for x in ((-c2 - sqrt(disc)) / (3 * d), (-c2 + sqrt(disc)) / (3 * d))
            if 0 < x < end
        )
    splits.sort()

    def poly(x):
        return ((d * x + c2) * x + b) * x + a

    roots = [0.0]
    for left, right in itertools.pairwise(splits):
        fl = poly(left)
        if fl == 0:
            roots.append(left)
        if fl * poly(right) >= 0:
            continue
        for _ in range(72):
            mid = (left + right) / 2
            if fl * poly(mid) <= 0:
                right = mid
            else:
                left, fl = mid, poly(mid)
        roots.append((left + right) / 2)
    return roots


def forecast(info, templates):
    """Calibrate b and linear nuisance terms and predict measured long-wave bins."""
    obs, W, K = info["training"], info["precision"], info["cross"]
    n = len(obs)
    f0, f1, f2, *linear = templates
    L = [col[:n] for col in linear]
    WL = [product(W, col) for col in L]
    normal_inv = inverse([[dot(x, y) for x in L] for y in WL])

    def fit_linear(vec):
        return product(normal_inv, product(WL, vec))

    def project(vec):
        nuisance = fit_linear(vec)
        return [u - dot(nuisance, row) for u, row in zip(vec, zip(*L), strict=True)]

    y = [v - u for v, u in zip(obs, f0[:n], strict=True)]
    data, g1, g2 = map(project, (y, f1[:n], f2[:n]))
    w1, w2 = product(W, g1), product(W, g2)
    roots = positive_roots(
        (
            -dot(w1, data),
            dot(w1, g1) - 2 * dot(w2, data),
            3 * dot(w1, g2),
            2 * dot(w2, g2),
        )
    )

    def chisq(b):
        res = [v - b * u - b * b * t for v, u, t in zip(data, g1, g2, strict=True)]
        return dot(res, product(W, res))

    bias = min(roots, key=chisq)
    nuisance = fit_linear(
        [v - bias * u - bias**2 * t for v, u, t in zip(y, f1[:n], f2[:n], strict=True)]
    )
    theory = [
        a + bias * u + bias * bias * v + dot(nuisance, l)
        for a, u, v, *l in zip(*templates, strict=True)
    ]
    correction = product(K, [v - u for v, u in zip(obs, theory[:n], strict=True)])
    predicted = [v + u for v, u in zip(theory[n:], correction, strict=True)]
    grad = [[u + 2 * bias * v for u, v in zip(f1, f2, strict=True)], *linear]
    weights = [product(W, col[:n]) for col in grad]
    variance = inverse([[dot(x[:n], y) for x in grad] for y in weights])
    target_grad = list(
        zip(
            *[
                [b - v for b, v in zip(col[n:], product(K, col[:n]), strict=True)]
                for col in grad
            ]
        )
    )
    cov = [
        [
            v + dot(a, product(variance, b))
            for b, v in zip(target_grad, row, strict=True)
        ]
        for a, row in zip(target_grad, info["conditional_cov"], strict=True)
    ]
    return {
        "predicted": predicted,
        "theory_target": theory[n:],
        "measurement_cov": cov,
        "bias": bias,
        "nuisance": nuisance,
        "calibration_chi2": chisq(bias),
    }
