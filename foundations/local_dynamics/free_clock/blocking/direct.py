"""Independent numerical solve varying every time edge and radial length."""

import numpy as np
from scipy.optimize import least_squares, root
from .layers import balances
from .study import EMPTY, LOAD


def split(lengths, radii):
    h = np.repeat(np.asarray(lengths) / 2, 2)
    x = np.empty(len(h) + 1)
    x[::2] = radii
    x[1::2] = (radii[:-1] + radii[1:]) / 2 + (np.asarray(lengths) / 2) ** 2
    return h, x


def whole(h, x, lam, mu):
    n = len(h)

    def system(y):
        lengths = y[:n]
        radii = np.r_[1.0, y[n : 2 * n - 1], 1.0]
        coef = lam if mu else y[-1]
        try:
            a, b = balances(lengths, radii, coef, mu)
        except (ValueError, ZeroDivisionError):
            return np.full(len(y), 1e4)
        return np.r_[a, b] if mu else np.r_[a, b, sum(lengths) - EMPTY]

    start = np.r_[h, x[1:-1]] if mu else np.r_[h, x[1:-1], lam]
    if n > 1:
        # First continue the previous radial solution on the symmetric slice.
        # This supplies a branch for the full, independent-edge Newton solve.
        half = n // 2

        def expand(y):
            l = y[:half]
            x = y[half:n]
            v = np.r_[l[::-1], l, x[:0:-1], x]
            return v if mu else np.r_[v, y[-1]]

        def symmetric(y):
            f = system(expand(y))
            return np.r_[f[half:n], f[n + half - 1 :]]

        guess = np.r_[h[half:], x[half:-1]]
        if not mu:
            guess = np.r_[guess, lam]
        seed = root(symmetric, guess, options={"xtol": 1e-11})
        if max(abs(symmetric(seed.x))) > 1e-10:
            seed = least_squares(symmetric, seed.x, ftol=1e-14, xtol=1e-14, gtol=1e-14)
        start = expand(seed.x)
        start[:n] += min(start[:n]) * 1e-6 * np.linspace(-1, 1, n)
    sol = root(system, start, options={"xtol": 1e-11})
    err = float(max(abs(system(sol.x))))
    if err > 8e-10:
        raise ArithmeticError(f"Direct solve residual {err}")
    return (
        sol.x[:n],
        np.r_[1.0, sol.x[n : 2 * n - 1], 1.0],
        (lam if mu else sol.x[-1]),
        err,
    )


def study(layers=(1, 2, 4, 8, 16, 32)):
    empty_h = load_h = np.array([EMPTY])
    empty_x = load_x = np.array([1.0, 1.0])
    lam = 0.25
    out = []
    for n in layers:
        if n > 1:
            empty_h, empty_x = split(empty_h, empty_x)
            load_h, load_x = split(load_h, load_x)
            # Even the initial grid markers are allowed to lose time symmetry.
            empty_h += 0.00002 * np.linspace(-1, 1, n) * min(empty_h)
            load_h += 0.00003 * np.linspace(-1, 1, n) * min(load_h)
        empty_h, empty_x, lam, e = whole(empty_h, empty_x, lam, 0.0)
        load_h, load_x, _, f = whole(load_h, load_x, lam, LOAD)
        out.append(
            dict(
                layers=n,
                lambda_empty=float(lam),
                loaded_clock=float(sum(load_h)),
                empty_lengths=empty_h.tolist(),
                empty_radii=empty_x.tolist(),
                loaded_lengths=load_h.tolist(),
                loaded_radii=load_x.tolist(),
                residual=max(e, f),
            )
        )
    return out


if __name__ == "__main__":
    import json

    print(json.dumps(study(), indent=2))
