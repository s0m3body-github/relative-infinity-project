"""Local count-preserving moves and exact onset and digitization bounds."""

from fractions import Fraction
from math import comb
from pathlib import Path
import csv

from gravity.quantum_exchange.triangle.registers import transitions

FIGURE = Path(__file__).resolve().parents[1] / "full_controller" / "figure_s3.csv"
COLUMN_NS = Fraction(1400, 663)


def reference_moves(state, cap, *, counter=False):
    """Attach an opposite reference shift to every actual supply shift."""
    site, a, b, r = state
    if min(a, b, r) < 0 or max(a, b) > cap or a + b + r != 2 * cap:
        raise ValueError("State is outside the reference sector")
    return [
        (dest, x, y, r + (a - x) + (b - y))
        for dest, x, y in transitions((site, a, b), cap, counter=counter)
    ]


def alignment_generator(vector, n):
    """Real nearest-neighbor preparation on 1,...,2n-1 in units of its hopping."""
    if type(n) is not int or n < 1 or len(vector) != 2 * n - 1:
        raise ValueError("Expected the interior of a positive-width ladder")
    padded = [0, *vector, 0]
    out = [2 * padded[m] - padded[m - 1] - padded[m + 1] for m in range(1, 2 * n)]
    out[n - 1] -= Fraction(2, n) * padded[n]
    return out


def overlap_two(n):
    if type(n) is not int or n < 1:
        raise ValueError("Positive integer width required")
    weights = [min(m, 2 * n - m) for m in range(2 * n + 1)]
    return Fraction(
        sum(a * b for a, b in zip(weights, weights[2:])),
        sum(w * w for w in weights),
    )


def onset_ratio(n, preparation, relative_quarters=0):
    """P3/P2 in the onset limit; relative = (common phase - loop phase)/(pi/2)."""
    if preparation in ("fixed", "uniform"):
        return Fraction(2)
    if preparation != "tagged" or type(relative_quarters) is not int:
        raise ValueError("Choose a supported preparation and integer quarter turns")
    return 2 * (1 + (-1) ** (relative_quarters % 2) * overlap_two(n))


def terminal_bound(time_ns):
    """Rational upper bound for P2+P3 using the nominal 2 MHz hop and pi < 22/7."""
    time_ns = Fraction(time_ns)
    if time_ns < 0:
        raise ValueError("Nonnegative time required")
    j_upper = 2 * Fraction(22, 7) * Fraction(2, 1000)
    return min(1, 5 * (j_upper * time_ns) ** 2)


def contrast_bound(length):
    """Uniform |D_pulse - D_open| on 0..200 ns, Gamma=j. Even lengths only."""
    if type(length) is not int or length <= 0 or length % 2:
        raise ValueError("Positive even number of pulse links required")
    quarter_integral = Fraction(11, 7) * Fraction(comb(length, length // 2), 2**length)
    returning_tail = Fraction(33, 35) * Fraction(81, 100) ** length
    return min(Fraction(2), 8 * (quarter_integral + returning_tail))


def onset_readings():
    """Both destinations visible before the first quarter of the 35 MHz modulation."""
    quarter_ns = Fraction(1000, 4 * 35)
    marks = {}
    with FIGURE.open() as source:
        for row in csv.DictReader(source):
            k, site = int(row["column"]), int(row["site"])
            if site in (2, 3) and k * COLUMN_NS <= quarter_ns:
                marks.setdefault(k, {})[site] = tuple(
                    Fraction(row[key])
                    for key in ("population", "graphic_low", "graphic_high")
                )
    return marks


if __name__ == "__main__":
    for name, quarter in (("tagged", -1), ("tagged", 0), ("uniform", 0), ("fixed", 0)):
        ratio = onset_ratio(24, name, quarter)
        print(name, quarter, "P3/P2 =", ratio, "interference probability =", ratio / 4)
    for k, pair in sorted(onset_readings().items()):
        if set(pair) == {2, 3}:
            upper = terminal_bound((k + Fraction(1, 2)) * COLUMN_NS)
            low = sum(values[1] for values in pair.values())
            print(
                "paired column", k, "lower graphic sum", low, "ideal upper bound", upper
            )
