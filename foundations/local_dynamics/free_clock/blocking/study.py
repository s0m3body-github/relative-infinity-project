"""Block outward from a reflection-symmetric cut using its two endpoint forces."""

from math import pi, sqrt, fsum
from .layers import Layer, bend, cut_derivative, density, response
from ..refinement import comparison, root


EMPTY = sqrt(33 / 4)
LOAD = 0.04
# Four-point Gauss-Legendre on [0,1]. Used for the numerical cut update only.
GAUSS = tuple(
    (0.5 + sign * sqrt((3 + n * 2 * sqrt(6 / 5)) / 7) / 2, (18 - n * sqrt(30)) / 72)
    for n in (-1, 1)
    for sign in (-1, 1)
)


def next_layer(old, lam):
    v = old.end
    x = old.s - v * v
    hv = old.h(lam)

    def integrals(d):
        samples = [(t, wt * cut_derivative(x, v + t * d, lam)) for t, wt in GAUSS]
        return fsum((1 - t) * j for t, j in samples), fsum(t * j for t, j in samples)

    jump = 2 * old.length * hv / cut_derivative(x, v, lam)
    for _ in range(32):
        left, right = integrals(jump)
        updated = old.length * hv / left
        if abs(updated - jump) < 1e-14 * (1 + abs(jump)):
            jump = updated
            break
        jump = updated
    else:
        raise ArithmeticError("Cut traction did not converge")
    u = v + jump
    s = x + u * u
    h = old.length * (hv / response(s, lam)) * (right / left)
    if h <= 0:
        raise ValueError("Transfer left the positive-duration branch")
    return Layer(h, u, u + h, s)


def march(half_count, h0, lam, mu):
    def at_centre(u, s):
        return (
            density(s, lam) - 2 * u * (u + h0) * response(s, lam) - 8 * pi * mu,
            (u + h0) * response(s, lam) - bend(s - u * u, 0, u),
        )

    u, s = root(at_centre, (0, 3 + 2.6 * mu + 0.05 * lam))
    segment = Layer(h0, u, u + h0, s)
    total = h0
    shortest = longest = h0
    residual = abs(segment.lapse_force(lam, mu))
    # Two local geometric checks plus the elapsed count suffice to advance.
    for _ in range(1, half_count):
        new = next_layer(segment, lam)
        x = segment.s - segment.end**2
        traction = (
            -segment.start * segment.h(lam)
            + new.end * new.h(lam)
            - bend(x, segment.end, new.start)
        )
        residual = max(residual, abs(traction), abs(new.lapse_force(lam, mu)))
        shortest = min(shortest, new.length)
        longest = max(longest, new.length)
        total += new.length
        segment = new
    return dict(
        boundary=segment.s - segment.end**2,
        clock=2 * total,
        shortest=shortest,
        longest=longest,
        residual=residual,
        centre_length=h0,
        coefficient=lam,
    )


def fit(half_count, start, lam, mu):
    # Unknowns are the first event duration and, only for the empty preparation,
    # the volume coefficient. The pointed ends of the star always have x=1.
    h, coef = start, lam

    def trial(h, coef):
        row = march(half_count, h, coef, mu)
        return row, [row["boundary"] - 1] + ([row["clock"] - EMPTY] if not mu else [])

    for _ in range(50):
        row, r = trial(h, coef)
        if max(map(abs, r)) < 2e-12:
            return row
        dh = max(2e-8, h * 1e-5)
        high = trial(h + dh, coef)[1]
        low = trial(h - dh, coef)[1]
        col = [(a - b) / (2 * dh) for a, b in zip(high, low)]
        if mu:
            delta_h, delta_c = -r[0] / col[0], 0.0
        else:
            high = trial(h, coef + 1e-6)[1]
            low = trial(h, coef - 1e-6)[1]
            other = [(a - b) / 2e-6 for a, b in zip(high, low)]
            det = col[0] * other[1] - col[1] * other[0]
            delta_h = (r[1] * other[0] - r[0] * other[1]) / det
            delta_c = (col[1] * r[0] - col[0] * r[1]) / det
        damping = 1.0
        for _ in range(25):
            try:
                new, rr = trial(h + damping * delta_h, coef + damping * delta_c)
                if new["shortest"] > 0 and max(map(abs, rr)) < max(map(abs, r)):
                    break
            except (ArithmeticError, ValueError, ZeroDivisionError):
                pass
            damping /= 2
        else:
            raise ArithmeticError("Could not improve boundary matching")
        h += damping * delta_h
        coef += damping * delta_c
    raise ArithmeticError("Boundary calibration did not converge")


def run(counts=tuple(2**j for j in range(11))):
    if counts[:2] not in ((1, 2), [1, 2]) or any(
        b != 2 * a for a, b in zip(counts, counts[1:])
    ):
        raise ValueError("Begin with the original star and bisect successively")
    coarse = comparison("Regge")
    rows = [
        dict(
            layers=1,
            simplices=4,
            empty_clock=EMPTY,
            loaded_clock=coarse["coarse_time"],
            coefficient=coarse["coarse_lambda"],
            residual=coarse["max_residual"],
            longest=coarse["coarse_time"],
        )
    ]
    ce = cl = EMPTY
    lam = 0.174
    for n in counts[1:]:
        empty = fit(n // 2, ce / 2, lam, 0.0)
        lam = empty["coefficient"]
        loaded = fit(n // 2, cl / 2, lam, LOAD)
        ce, cl = empty["centre_length"], loaded["centre_length"]
        rows.append(
            dict(
                layers=n,
                simplices=4 * n,
                empty_clock=empty["clock"],
                loaded_clock=loaded["clock"],
                coefficient=lam,
                empty_centre=ce,
                loaded_centre=cl,
                longest=max(empty["longest"], loaded["longest"]),
                shortest=min(empty["shortest"], loaded["shortest"]),
                residual=max(
                    empty["residual"],
                    loaded["residual"],
                    abs(empty["boundary"] - 1),
                    abs(loaded["boundary"] - 1),
                ),
            )
        )
    return rows


if __name__ == "__main__":
    import json

    print(json.dumps(run(), indent=2))
