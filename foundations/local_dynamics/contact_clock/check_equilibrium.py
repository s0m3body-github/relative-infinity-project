"""Numerically minimize the two-variable work independently of the scalar reduction."""

from decimal import Decimal as D, localcontext
from fractions import Fraction

from .shell_body import relaxed_rod


def minimum(mass, rule):
    def work(load, radius):
        if rule == "transfer":
            fraction = (2 - load) / (2 + load)
        else:
            fraction = (1 - load / 2) ** 2
        material = mass * (radius + fraction**2 / radius) / 2
        field = 50 * radius * load**2 / (100 - radius)
        return material + field

    step = D("1e-21")
    load, radius = mass, D(1)
    for _ in range(12):
        center = work(load, radius)
        right, left = work(load + step, radius), work(load - step, radius)
        above, below = work(load, radius + step), work(load, radius - step)
        load_gradient = (right - left) / (2 * step)
        radius_gradient = (above - below) / (2 * step)
        duu = (right - 2 * center + left) / step**2
        drr = (above - 2 * center + below) / step**2
        dur = (
            work(load + step, radius + step)
            - work(load + step, radius - step)
            - work(load - step, radius + step)
            + work(load - step, radius - step)
        ) / (4 * step**2)
        determinant = duu * drr - dur**2
        du = (drr * load_gradient - dur * radius_gradient) / determinant
        dr = (duu * radius_gradient - dur * load_gradient) / determinant
        load, radius = load - du, radius - dr
        if max(abs(du), abs(dr)) < D("1e-34"):
            return Fraction(load), Fraction(radius)
    raise ArithmeticError("Two-variable minimization did not converge")


def check():
    with localcontext() as context:
        context.prec = 78
        for rule in ("transfer", "two checks"):
            for i in range(1, 21):
                bounds = relaxed_rod(Fraction(i, 400), rule)
                load, radius = minimum(D(i) / 400, rule)
                assert bounds["load"][0] <= load <= bounds["load"][1]
                assert bounds["radius"][0] <= radius <= bounds["radius"][1]


if __name__ == "__main__":
    check()
    print("All 40 independent equilibria fall within the rational bounds.")
