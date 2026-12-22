"""Displacement resolution of a radius-12 Thirring intensity window.

Floating-point diagnostics only. The optional quadrature assumes that the
sampled branch parametrizes the speed image once. No onset or global upper
bound is inferred from this file.
"""
import json
from math import atan, atanh, cos, cosh, isclose, log1p, sin, sinh, sqrt, tan, tanh, acosh
from pathlib import Path

EPS = .01


def parameters(a, b):
    k = sin(a) / sqrt(1-b*b)
    return k, sin(a)*sinh(24*k), cos(a)*cosh(24*k)


def profile(x, a, b):
    k = sin(a) / sqrt(1-b*b)
    f = lambda y: atan(tan(a/2)*tanh(k*y))
    return (5/3)*(f(x+12)-f(x-12))


def modulus(d, a, b):
    """Return maximum absolute reading difference and a maximizing x >= 0."""
    k, A, B = parameters(a, b)
    h = k*d
    c = A*A+B*B+sinh(h)**2
    p = B*cosh(h)
    # Unique zero after cosh(h) of z^3-(c+2)z-2p.
    lo, hi = cosh(h), 2*cosh(h)
    def cubic(z):
        return z*(z*z-c-2)-2*p
    while cubic(hi) < 0:
        hi *= 2
    for _ in range(55):
        z = (lo+hi)/2
        if cubic(z) < 0:
            lo = z
        else:
            hi = z
    z = (lo+hi)/2
    ratio = 2*A*sinh(h)*sqrt(z*z-1)/(z*z+2*p*z+c)
    return (5/3)*atan(ratio), (acosh(z)-h)/(2*k)


def resolution(a, b, eps=EPS):
    if not 0 < 2*eps < profile(0, a, b):
        raise ValueError("threshold outside the strictly increasing range")
    lo, hi = 0., 1.
    while modulus(hi, a, b)[0] < 2*eps:
        hi *= 2
    for _ in range(51):
        d = (lo+hi)/2
        if modulus(d, a, b)[0] < 2*eps:
            lo = d
        else:
            hi = d
    return (lo+hi)/2


def check_profile(a, b):
    d = resolution(a, b)
    k, _, _ = parameters(a, b)
    ideal = 2*atanh(tan(3*EPS/5)/tan(a/2))/k
    if not ideal < d < .67:
        raise ArithmeticError("single-edge bound")
    for gap in (d/2, d, .67, .68, 2., 6., 12., 24., 48.):
        val, x = modulus(gap, a, b)
        direct = profile(x, a, b) - profile(x+gap, a, b)
        if not isclose(val, direct, abs_tol=2e-13, rel_tol=0):
            raise ArithmeticError("profile versus cubic")
        # Also sample both tails, both edges and the interior directly.
        for j in range(-96, 97):
            y = j/2
            if abs(profile(y, a, b) - profile(y+gap, a, b)) > val+2e-13:
                raise ArithmeticError("sample exceeds the proposed maximum")
    if abs(modulus(d, a, b)[0]-2*EPS) > 2e-13:
        raise ArithmeticError("root")
    return d


def main():
    rows = json.loads((Path(__file__).parent / "data/branch.json").read_text())["rows"]
    grid = {r["j"]:r for r in rows}
    distances = {r["j"]:check_profile(r["a"], r["velocity"]) for r in rows}
    for a in (.19, .30):
        for h in (.045, .105):
            print("Box corner", a, h, "D", check_profile(a, tanh(h)))
    if any(u["velocity"] >= v["velocity"] for u, v in zip(rows, rows[1:])):
        raise ArithmeticError("sampled ordering")
    print("Sampled resolutions", min(distances.values()), max(distances.values()))
    q = {j:log1p(r["velocity"]) for j,r in grid.items()}
    for n in (32, 64, 128, 256):
        points = [13 + 2*i/n for i in range(n+1)]
        total = sum((q[j]-q[i])*(1/distances[i]+1/distances[j])/2
                    for i,j in zip(points,points[1:]))
        print(n+1, "samples, trapezoid estimate", format(total, ".12f"))
    print("Checked", len(rows), "profiles and four box corners")


if __name__ == "__main__":
    main()
