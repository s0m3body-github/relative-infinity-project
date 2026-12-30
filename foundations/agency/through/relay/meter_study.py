"""Exact unbiased readout, tied-mask adverse control and inter-run drift."""
from fractions import Fraction
from itertools import product
from .batch import submit, tests
from .meter import read, mean, expectation
from .word import populations

PARTS = list(map(str, range(16)))


def evaluate(part):
    if part == "tests":
        return tests(__package__ + ".test_meter")
    idx = int(part)
    if idx < 8:
        # Distinct signed words for every 3-command history at three reads.
        flags, tied_errors = [], 0
        for b, c in product(range(8), repeat=2):
            target = int(idx == b == c)
            if mean(idx, b, c, 3) != target:
                flags.append("meter")
            tied = mean(idx, b, c, 3, reuse=True)
            if tied != int(b == c):
                flags.append("tied prediction")
            tied_errors += tied != target
        return dict(flags=flags, histories=64, tied_errors=tied_errors)
    setting = idx-8
    signs = (bool(setting & 1), bool(setting & 2))
    x = setting >> 2
    rates = [expectation(group, signs, x) for group in populations(2)]
    actual = rates[0] - rates[1]
    expected = Fraction(int(all(signs)), 3)
    return dict(flags=[] if actual == expected else ["drift"], rates=list(map(str, rates)))


def review(rows):
    flags, curves = [], []
    for j in range(9):
        s = Fraction(j, 8)
        weights = [(1-s)**2, s*(1-s), s*(1-s), s*s]
        values = [sum(w*Fraction(rows[str(8+i)]["rates"][k])
                      for i, w in enumerate(weights)) for k in range(2)]
        if values[0]-values[1] != s*s/3:
            flags.append("retention")
        curves.append([str(v) for v in (s, *values, values[0]-values[1])])
    if any(rows[str(i)] != rows[str(i+4)] for i in range(8, 12)):
        flags.append("asymmetry")
    # Independent Walsh inversion on differences for a linear parity pointer.
    # An unbiased representation of delta_(0,0) needs equal mass on every key.
    inverse = []
    for r, s in product(range(8), repeat=2):
        numerator = sum(read(0, b, c, r, s, 3)*int(b == c == 0)
                        for b, c in product(range(8), repeat=2))
        inverse.append(numerator)
    if set(inverse) != {1}:
        flags.append("mask")
    return dict(flags=flags, tests=rows["tests"]["tests"], curves=curves,
                histories=sum(rows[k]["histories"] for k in PARTS[:8]),
                tied_errors=sum(rows[k]["tied_errors"] for k in PARTS[:8]),
                nonzero_keys=len(inverse))


if __name__ == "__main__":
    submit("meter", PARTS, ["cut.py", "word.py", "meter.py", "test_meter.py"], evaluate, review)
