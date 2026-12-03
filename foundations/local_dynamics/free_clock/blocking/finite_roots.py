"""Interval existence and local uniqueness of the matched finite clock branches."""

from fractions import Fraction as Q
from functools import lru_cache
from math import comb
from .interval import I, SCALE, PI, angle, box, point
from .certificate import coefficients, equation


def angle_at_cut(x, v, w):
    """Oriented radial area force and its partial derivative at fixed velocities."""
    sv, sw = x + v.square(), x + w.square()
    pv, pw = (3 * sv - 8).sqrt(), (3 * sw - 8).sqrt()
    if (v * w).lo > 0:
        den = w * pv + v * pw
        diff = (w - v) * (w + v) / den
        deriv = -3 * diff * (w / pv + v / pw) / (2 * den)
    else:
        den = 3 * x - 8
        diff = (w * pv - v * pw) / den
        deriv = (3 * (w / pv - v / pw) / 2 - 3 * diff) / den
    norm = ((sv - 2) * (sw - 2)).sqrt()
    k = diff / norm
    kx = deriv / norm - k * (1 / (sv - 2) + 1 / (sw - 2)) / 2
    y = -2 * (x - 2) * k.square()
    assert y.absmax() <= Q(1, 8)
    f = fp = point(0)
    for j in range(20, -1, -1):
        fp = fp * y + f
        f = f * y + point(Q(comb(2 * j, j), 4**j * (2 * j + 1)))
    # Bound the two tails by geometric sums using coefficients no larger than one.
    err = point(Q(8, 7) * Q(1, 8) ** 21)
    f += I(-err.hi, err.hi)
    err = point((21 * Q(8, 7) + Q(8, 49)) * Q(1, 8) ** 20)
    fp += I(-err.hi, err.hi)
    return 12 * k * f, 12 * (kx * f + k * fp * (-2 * k.square() - 4 * (x - 2) * k * kx))


def equations(y, n):
    size = len(y)
    lam = y[2 * n - 1]
    zero = point(0)
    F = []
    jac = []

    def add(value, terms):
        row = [zero] * size
        for column, weight in terms:
            if column is not None:
                row[column] = row[column] + weight
        F.append(value)
        jac.append(row)

    for start, mu in ((0, 0), (2 * n, Q(1, 25))):
        hs = y[start : start + n]
        xs = [point(1), *y[start + n : start + 2 * n - 1], point(1)]
        for x in xs[1:-1]:
            for null in (2, Q(8, 3)):
                offset = x - null
                assert offset.lo > 0 or offset.hi < 0
        last = None
        for i, (l, x, b) in enumerate(zip(hs, xs, xs[1:])):
            u = (x - b) / (2 * l) - l / 2
            v = u + l
            s = x + u.square()
            r = (3 * s - 8).sqrt()
            h, k, hp = coefficients(s, lam)
            z = u * v
            cols = [
                start + i,
                start + n + i - 1 if i else None,
                start + n + i if i < n - 1 else None,
            ]
            du = [-v / l, 1 / (2 * l), -1 / (2 * l)]
            dv = [du[0] + 1, du[1], du[2]]
            ds = [2 * u * d + int(j == 1) for j, d in enumerate(du)]
            lapse = [
                (h + k - 2 * z * hp) * sd - 2 * h * (ud * v + u * vd)
                for sd, ud, vd in zip(ds, du, dv)
            ]
            add(
                equation(s, z, lam, mu),
                [*zip(cols, lapse), (2 * n - 1, 2 * z / r - 2 * r / 3)],
            )
            if last:
                vel, previous, contributions, coef = last
                bend, bx = angle_at_cut(x, vel, u)
                current = [
                    vd * h + v * hp * sd - k * ud for sd, ud, vd in zip(ds, du, dv)
                ]
                add(
                    previous + v * h - bend,
                    [
                        *contributions,
                        *zip(cols, current),
                        (cols[1], -bx),
                        (2 * n - 1, coef - v / r),
                    ],
                )
            end_deriv = [
                -ud * h - u * hp * sd + k * vd for sd, ud, vd in zip(ds, du, dv)
            ]
            last = v, -u * h, list(zip(cols, end_deriv)), u / r
        if not mu:
            add(sum(hs, zero) - point("8.25").sqrt(), [(j, point(1)) for j in range(n)])
    return F, jac


def preconditioner(jac):
    # The midpoint matrix only chooses a preconditioner. The contraction check
    # below includes its rounding and the full interval Jacobian.
    n = len(jac)
    rows = [
        [Q(e.lo + e.hi, 2 * SCALE) for e in row] + [Q(i == j) for j in range(n)]
        for i, row in enumerate(jac)
    ]
    for i in range(n):
        best = max(range(i, n), key=lambda j: abs(rows[j][i]))
        rows[i], rows[best] = rows[best], rows[i]
        pivot = rows[i][i]
        rows[i] = [a / pivot for a in rows[i]]
        for j in range(n):
            if j != i and rows[j][i]:
                q = rows[j][i]
                rows[j] = [a - q * b for a, b in zip(rows[j], rows[i])]
    return [[I(e.lo, e.lo) for val in row[n:] for e in [point(val)]] for row in rows]


def verify(row, radius=Q(1, 10**9)):
    n = row["layers"]
    witness = [
        *row["empty_lengths"],
        *row["empty_radii"][1:-1],
        row["lambda_empty"],
        *row["loaded_lengths"],
        *row["loaded_radii"][1:-1],
    ]
    centre = [I(v.lo, v.lo) for w in witness for v in [point(Q(str(w)))]]
    rad = point(radius).hi
    region = [I(a.lo - rad, a.lo + rad) for a in centre]
    f, mid = equations(centre, n)
    _, J = equations(region, n)
    R = preconditioner(mid)
    defect = contraction = Q(0)
    size = len(centre)
    for i, r in enumerate(R):
        defect = max(defect, sum((v * w for v, w in zip(r, f)), point(0)).absmax())
        norm = Q(0)
        for j in range(size):
            product = sum(
                (r[k] * J[k][j] for k in range(size) if J[k][j].lo or J[k][j].hi),
                point(0),
            )
            norm += (int(i == j) - product).absmax()
        contraction = max(contraction, norm)
    assert defect + contraction * Q(rad, SCALE) < Q(rad, SCALE), (
        float(defect),
        float(contraction),
    )
    return dict(
        layers=n,
        lambda_empty=region[2 * n - 1].strings(),
        loaded_clock=sum(region[2 * n : 3 * n], point(0)).strings(),
        newton_defect=point(defect).strings(15)[-1],
        contraction=point(contraction).strings(8)[-1],
        radius=str(radius),
    )


if __name__ == "__main__":
    import json
    from decimal import Decimal
    from pathlib import Path

    rows = json.loads(
        (Path(__file__).with_name("results") / "direct.json").read_text(),
        parse_float=Decimal,
    )
    print(json.dumps([verify(r) for r in rows if r["layers"] in (4, 8)], indent=2))
