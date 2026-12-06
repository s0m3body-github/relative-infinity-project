"""One reciprocal encounter linking the detected orbitals to each other and to the hidden states."""

from functools import cache
from pathlib import Path
from ... import readout
from ..material_channels import rules

HERE = Path(__file__).parent
DATA = HERE / "data"


def apply(visible, hidden, coupling, dipole, strength):
    """Eliminate the hidden block in the Cayley update of V = [[D,C],[C^T,0]]."""
    n = len(visible)
    if (
        n == 0
        or len(dipole) != n - 1
        or len(coupling) != n
        or any(len(row) != len(hidden) for row in coupling)
    ):
        raise ValueError(
            "The first visible orbital is 2s, followed by its open 2p waves"
        )
    if strength == 0:
        return list(visible), list(hidden)
    t = strength / 2
    # The real part is I + t² C C^T. Its positive definiteness guarantees every pivot.
    matrix = []
    for i, (b, row) in enumerate(zip(visible, coupling, strict=True)):
        line = []
        for j, other in enumerate(coupling):
            d = (
                dipole[j - 1]
                if i == 0 and j
                else dipole[i - 1] if j == 0 and i else 0.0
            )
            line.append(
                (i == j)
                + t * t * sum(x * y for x, y in zip(row, other, strict=True))
                - 1j * t * d
            )
        line.append(
            2 * (b + 1j * t * sum(c * h for c, h in zip(row, hidden, strict=True)))
        )
        matrix.append(line)
    for i in range(n):
        for j in range(i + 1, n):
            ratio = matrix[j][i] / matrix[i][i]
            for k in range(i + 1, n + 1):
                matrix[j][k] -= ratio * matrix[i][k]
    solved = [0j] * n
    for i in reversed(range(n)):
        solved[i] = (
            matrix[i][-1] - sum(matrix[i][j] * solved[j] for j in range(i + 1, n))
        ) / matrix[i][i]
    b = [v - z for v, z in zip(solved, visible, strict=True)]
    h = [
        z + 1j * t * sum(coupling[i][j] * solved[i] for i in range(n))
        for j, z in enumerate(hidden)
    ]
    return b, h


def with_elastic(visible, hidden, elastic, coupling, dipole, ground_column, strength):
    if len(ground_column) != len(visible):
        raise ValueError("Missing elastic coupling")
    expanded = [[a, *row] for a, row in zip(ground_column, coupling, strict=True)]
    b, h = apply(visible, [elastic, *hidden], expanded, dipole, strength)
    return b, h[1:], h[0]


@cache
def dipoles(count):
    return readout.archive(DATA / f"dipole{count}.json")


def spin_update(kind, b, h, C, d, g, count):
    if kind == "mixed":
        return apply(b, h, C, d, g)
    if kind == "sequential-dipole":
        from ..material_channels.measurements import calibration

        b, h = rules.cayley_pair(b, h, C, calibration(count, "coulomb"))
        s, p = rules.cayley_pair(b[:1], b[1:], [d], g)
        return s + p, h
    raise ValueError(f"Unknown orbital interaction {kind}")
