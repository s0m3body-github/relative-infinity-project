"""Finite hydrogenic E1 decay tree, with all allowed downward transitions to n=1 or n=2."""

from bisect import bisect_left
import csv
from fractions import Fraction
from functools import cache
from hashlib import sha256
from math import comb, factorial, fsum
from zipfile import ZipFile
from .detector import DATA
from ..orbital_mixing import ccc


@cache
def radial(n, l):
    scale = Fraction(2, n)
    norm_squared = scale**3 * Fraction(factorial(n - l - 1), 2 * n * factorial(n + l))
    # Polynomial multiplying the hydrogenic exponential, in powers of r.
    coeff = tuple(
        ((-1) ** i * comb(n + l, n - l - 1 - i) * scale ** (l + i) / factorial(i))
        for i in range(n - l)
    )
    return norm_squared, coeff


@cache
def rate(n, l, k, j):
    if k >= n or abs(j - l) != 1 or j >= k:
        return Fraction(0)
    na, pa = radial(n, l)
    nb, pb = radial(k, j)
    decay = Fraction(1, n) + Fraction(1, k)
    integral = sum(
        a * b * factorial(3 + l + j + i + h) / decay ** (4 + l + j + i + h)
        for i, a in enumerate(pa)
        for h, b in enumerate(pb)
    )
    frequency = (Fraction(1, k * k) - Fraction(1, n * n)) / 2
    return frequency**3 * Fraction(max(l, j), 2 * l + 1) * na * nb * integral**2


@cache
def destinations(n, l):
    if not 0 <= l < n:
        raise ValueError("Invalid hydrogen orbital")
    if n <= 2:
        endpoint = {(1, 0): 0, (2, 0): 1, (2, 1): 2}[n, l]
        return tuple(float(endpoint == s) for s in range(3))
    children = [
        (k, j, rate(n, l, k, j))
        for k in range(1, n)
        for j in (l - 1, l + 1)
        if 0 <= j < k
    ]
    total = sum(r for _, _, r in children)
    return tuple(
        fsum(float(r / total) * destinations(k, j)[s] for k, j, r in children)
        for s in range(3)
    )


def extract(archive):
    if sha256(archive.read_bytes()).hexdigest() != ccc.ARCHIVE:
        raise ValueError("Unexpected Curtin archive")
    output = []
    with ZipFile(archive) as source:
        for n in range(3, 11):
            for l in range(n):
                state = chr(48 + n) + "SPDFGHIJKL"[l]
                text = source.read(state + ".1S").decode().splitlines()
                if "1S ->  " + state not in text[0] or "a0^2" not in text[0]:
                    raise ValueError(state)
                pairs = {float(s[0]): s[1] for line in text[2:] if (s := line.split())}
                energies = sorted(pairs)
                for e in (55, 100, 200):
                    idx = bisect_left(energies, e)
                    lo, hi = energies[idx - 1 : idx + 1]
                    output.append([n, l, e, lo, pairs[lo], hi, pairs[hi]])
    with (DATA / "ccc-higher.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            ["n", "l", "energy", "low_eV", "low_cross", "high_eV", "high_cross"]
        )
        writer.writerows(output)


@cache
def feed(energy, minimum=3, maximum=9):
    terms = []
    with (DATA / "ccc-higher.csv").open() as stream:
        for row in csv.DictReader(stream):
            n, l = int(row["n"]), int(row["l"])
            if int(row["energy"]) != energy or not minimum <= n <= maximum:
                continue
            lo, hi = float(row["low_eV"]), float(row["high_eV"])
            t = (energy - lo) / (hi - lo)
            q = (1 - t) * float(row["low_cross"]) + t * float(row["high_cross"])
            terms.append([q * b for b in destinations(n, l)])
    if not terms:
        raise ValueError("Missing cascade parents")
    return dict(
        zip(
            ("ground", "metastable", "prompt"),
            map(fsum, zip(*terms, strict=True)),
            strict=True,
        )
    )


if __name__ == "__main__":
    from argparse import ArgumentParser
    from pathlib import Path

    p = ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    extract(p.parse_args().archive)
