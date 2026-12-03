"""Compute the physical characteristic by exact elimination of a gauge-fixed minor."""

from functools import lru_cache
from math import lcm
from flint import fmpq as Q, fmpz_mpoly_ctx
from .symbol import symbol, KEPT, GAUGE_MASKS

CTX = fmpz_mpoly_ctx.get(("x", "y", "z"), ordering="degrevlex")
X, Y, Z = CTX.gens()


def determinant(matrix):
    """Fraction-free elimination; remove inexpensive rows and columns first."""
    rows = [r[:] for r in matrix]
    count = len(rows)
    last = CTX.constant(1)
    sign = 1
    for i in range(count - 1):
        choices = (
            (len(rows[a][b]), a, b)
            for a in range(i, count)
            for b in range(i, count)
            if rows[a][b]
        )
        _, a, b = min(choices)
        if a != i:
            rows[i], rows[a] = rows[a], rows[i]
            sign = -sign
        if b != i:
            for row in rows:
                row[i], row[b] = row[b], row[i]
            sign = -sign
        pivot = rows[i][i]
        for a in range(i + 1, count):
            for b in range(i + 1, count):
                val = rows[a][b] * pivot - rows[a][i] * rows[i][b]
                rows[a][b] = val / last
        last = pivot
    return sign * rows[-1][-1]


def gauge_product(w):
    # Product (z^m-1)(z^-m-1) for the four omitted rows; the constant Gram factor is immaterial.
    factors = [((m >> 1) & 1, (m >> 2) & 1, (m >> 3) & 1, m & 1) for m in GAUGE_MASKS]
    out = {}
    out[(0, 0, 0)] = Q(1)
    for *shift, t in factors:
        nex = {}
        for k, v in out.items():
            for n, c in [(0, 2), (1, -Q(w) ** t), (-1, -Q(w) ** (-t))]:
                loc = tuple(i + n * j for i, j in zip(k, shift))
                nex[loc] = nex.get(loc, 0) + v * c
        out = nex
    return {k: v for k, v in out.items() if v}


def polynomial(terms):
    mins = tuple(min(k[i] for k in terms) for i in range(3))
    common = lcm(*(int(v.q) for v in terms.values()))
    pol = CTX.from_dict(
        {
            tuple(k[i] - mins[i] for i in range(3)): int(v * common)
            for k, v in terms.items()
        }
    )
    return pol, mins, common


@lru_cache(maxsize=10)
def physical_at(tilt, w, clock_minor=False):
    w = Q(w)
    from .symbol import MASKS

    kept = [i for i in KEPT if not clock_minor or MASKS[i] != 1]
    size = len(kept)
    vals = {}
    for (i, j, exp), v in symbol(tilt).items():
        if i not in kept or j not in kept:
            continue
        a, b = kept.index(i), kept.index(j)
        d = vals.setdefault((a, b), {})
        k = exp[:3]
        d[k] = d.get(k, 0) + v * w ** exp[-1]
    vals = {k: {p: v for p, v in d.items() if v} for k, d in vals.items()}
    minima = [
        tuple(
            min(k[c] for (r, j), d in vals.items() if r == i for k in d)
            for c in range(3)
        )
        for i in range(size)
    ]
    denominators = [
        lcm(*(int(v.q) for (a, b), d in vals.items() if a == i for v in d.values()))
        for i in range(size)
    ]
    mat = [
        [
            CTX.from_dict(
                {
                    tuple(k[c] - minima[i][c] for c in range(3)): int(
                        v * denominators[i]
                    )
                    for k, v in vals.get((i, j), {}).items()
                }
            )
            for j in range(size)
        ]
        for i in range(size)
    ]
    value = determinant(mat)
    gauge, gm, den = polynomial(gauge_product(w))
    # Laurent monomial shifts may put some monomial of the gauge in the denominator.
    # Its normalized polynomial has coordinatewise minimum zero.
    num = value / gauge
    from math import prod

    scale = Q(den, prod(denominators))
    offset = tuple(sum(row[c] for row in minima) - gm[c] for c in range(3))
    return {
        tuple(int(v) + off for v, off in zip(k, offset)): scale * a
        for k, a in num.to_dict().items()
    }


if __name__ == "__main__":
    import sys, time

    for tilt in (1, -1):
        for w in (1, -1, 2, -2, 3):
            start = time.monotonic()
            out = physical_at(tilt, w)
            print(
                tilt,
                w,
                len(out),
                [sorted({k[j] for k in out}) for j in range(3)],
                "at origin",
                sum(out.values()),
                "sec",
                round(time.monotonic() - start, 2),
                flush=True,
            )
