"""Exact rank checks for additive, energy-conserving generators on finite graphs."""

import argparse
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import numpy as np
from foundations.local_dynamics.phase_carrier.study import save


def hermitian(n):
    """Integer realification of the diagonal, real bond and imaginary bond bases."""
    out = {}
    for i in range(n):
        d = np.zeros((2 * n, 2 * n), dtype=int)
        d[i, i] = d[n + i, n + i] = 1
        out[i, i, "D"] = d
    for i, j in combinations(range(n), 2):
        r = np.zeros((n, n), dtype=int)
        r[i, j] = r[j, i] = 1
        z = np.zeros_like(r)
        out[i, j, "X"] = np.block([[r, z], [z, r]])
        r[j, i] = -1
        out[i, j, "Y"] = np.block([[z, -r], [r, z]])
    return out


def exact_rank(matrix):
    independent = {}
    for raw in matrix:
        row = {int(j): Q(int(raw[j])) for j in np.flatnonzero(raw)}
        while row:
            j = min(row)
            c = row[j]
            if j not in independent:
                independent[j] = {k: v / c for k, v in row.items()}
                break
            for k, v in independent[j].items():
                a = row.get(k, 0) - c * v
                if a:
                    row[k] = a
                else:
                    row.pop(k, None)
    return len(independent)


def count(n, edges, complex_links=False, superpose=True):
    basis = hermitian(n)
    controls = [
        v
        for (i, j, k), v in basis.items()
        if i == j or ((i, j) in edges and (k == "X" or complex_links))
    ]
    p = len(controls)
    comm = np.array([[u @ h - h @ u for u in basis.values()] for h in controls])
    rows = []
    for i, j in combinations_with_replacement(range(p), 2):
        if i != j and not superpose:
            continue
        a = np.zeros((p, n * n, (2 * n) ** 2), dtype=int)
        a[i] += comm[j].reshape(n * n, -1)
        if i != j:
            a[j] += comm[i].reshape(n * n, -1)
        rows.append(a.reshape(p * n * n, -1).T)
    unknowns = p * n * n
    return p, unknowns - exact_rank(np.concatenate(rows))


def run(out):
    rows = []
    for n, edges, name in (
        (2, {(0, 1)}, "pair"),
        (3, {(0, 1), (1, 2)}, "path"),
        (3, {(0, 1), (0, 2), (1, 2)}, "loop"),
        (3, {(0, 1)}, "one disconnected site"),
    ):
        for both in (False, True):
            for superpose in (False, True):
                p, d = count(n, edges, both, superpose)
                if superpose and name != "one disconnected site":
                    assert d == p + 1
                rows.append(
                    dict(
                        graph=name,
                        bond_quadratures=1 + both,
                        simultaneous=superpose,
                        controls=p,
                        solutions=d,
                        after_common_phase=d - p,
                    )
                )
    save(out / "generator_dimensions.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/prepared-exchange"))
    out = p.parse_args().out
    out.mkdir(exist_ok=True, parents=True)
    run(out)
