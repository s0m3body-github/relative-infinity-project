"""Bray and Stelbovics 1992, Table II, printed 52CC entries at 54.4 eV."""

from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from .data import save, sha

ROOT = Path("build/target-bridge")
SOURCE = Path("build/hydrogen-collision-response/bray92.pdf")
# J, S, real and imaginary parts of 1s -> 2p with outgoing ell=J-1.
ROWS = [
    (3, 0, "1.64e-2", "2.05e-3"),
    (3, 1, "1.14e-2", "6.08e-3"),
    (4, 0, "1.56e-2", "-2.17e-4"),
    (4, 1, "1.35e-2", "3.73e-3"),
]


def abs_lower(s):
    v = Decimal(s)
    return max(0, abs(Fraction(v)) - Fraction(10) ** v.as_tuple().exponent / 2)


def lower():
    # 4 pi^3 k_f/k_i. Here k_f/k_i = sqrt(1 - excitation/E).
    # Even 11 eV for the 1s -> 2p gap and 54 eV incident suffice.
    assert 1 - Fraction(11, 54) > Fraction(89, 100) ** 2
    factor = 4 * Fraction("3.14159") ** 3 * Fraction("0.89")
    return factor * sum(
        (2 * j + 1) * Fraction(2 * s + 1, 4) * (abs_lower(r) ** 2 + abs_lower(i) ** 2)
        for j, s, r, i in ROWS
    )


if __name__ == "__main__":
    assert (
        sha(SOURCE)
        == "46781e9a9d2de3161365101f7a041f28c49c8e75c7dabeb6817a4930d3942de1"
    )
    t = lower()
    result = dict(
        source=sha(SOURCE),
        doi="10.1103/PhysRevA.46.6995",
        page=7006,
        table="II",
        rows=ROWS,
        printed="2.32[-1]",
        upper="0.2325",
        lower_exact=str(t),
        lower=float(t),
        code=sha(__file__),
    )
    print(result)
    save(ROOT / "source.json", result)
