"""Recompute the finite reactance by integration by parts across logarithmic zeros."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from scipy.integrate import quad
from . import finite_source as fs, finite_train as ft
from .data import save, sha
from .g_return import jsonable


def by_parts(shape, p, arc, sign, width):
    """The compact density vanishes at both ends of the radial interval."""
    r = shape.radius
    k = p * (np.pi if arc else 1.0)
    cuts, d, _ = fs.geometry(shape.i, shape.neighbor)

    def f(t):
        return max(0.0, 1 - t * t) ** 2

    def slope(t):
        return -4 * t * max(0.0, 1 - t * t)

    def profile(x):
        return f(x + d) + shape.neighbor * f(x - d)

    def integrand(x):
        deriv = slope(x + d) + shape.neighbor * slope(x - d)
        return (
            2
            * profile(x)
            * deriv
            * np.log(abs(np.sin(k * (r + width * x) + sign * np.pi / 2)))
        )

    norm = quad(lambda x: profile(x) ** 2, cuts[0], cuts[-1], points=cuts)[0]
    roots = [
        ((j - sign / 2) * np.pi / k - r) / width
        for j in range(-1, int(k * (r + width * cuts[-1]) / np.pi) + 3)
    ]
    zeros = [
        x for x in roots if cuts[0] < x < cuts[-1] and min(abs(x - cuts)) > 1.0e-10
    ]
    v, err = quad(
        integrand,
        cuts[0],
        cuts[-1],
        points=[*cuts, *zeros],
        epsabs=2.0e-10,
        epsrel=2.0e-10,
        limit=400,
    )
    return -v / (k * width * norm), err / (k * width * norm)


def run():
    data = []
    for name, i in [("two", 775), ("two", 337), ("supply", 188)]:
        shape = fs.ts.PAIRS[i][0] if name == "two" else fs.es.SHAPES[i]
        sign = 0 if name == "two" else int(fs.pr.LAWS[27, 2])
        arc = 1 if name == "two" else int(fs.pr.LAWS[27, 1])
        for e in [54.375, 54.39, 54.3943, 54.4, 54.41, 54.425, 100.0]:
            k = e / fs.es.HARTREE
            p = np.sqrt(k * (2 + k / fs.es.C**2))
            values = {"point": fs.impedance(shape, p, arc, sign, 0.0)}
            for w, width in fs.WIDTHS.items():
                direct, err = by_parts(shape, p, arc, sign, width)
                q = fs.impedance(shape, p, arc, sign, width, 16)
                q2 = fs.impedance(shape, p, arc, sign, width, 32)
                if abs(direct - q) > 1e-7 or abs(q - q2) > 1e-9:
                    raise ArithmeticError((i, e, w, direct, q, q2))
                values[w] = dict(q=q, refined=q2, integrated=direct, error=err)
            data.append(
                dict(
                    source=i,
                    radius=shape.radius,
                    arc=arc,
                    sign=sign,
                    energy=e,
                    p=p,
                    **values
                )
            )
            print(
                i,
                e,
                values["point"],
                values["full"]["q"],
                values["slow"]["q"],
                flush=True,
            )
    save(
        ft.ROOT / "radial.json",
        jsonable(dict(code=sha(__file__), law=sha(fs.__file__), tests=data)),
    )


if __name__ == "__main__":
    run()
