"""Finite contacts acting on the two spin-resolved outgoing hydrogen states."""

from math import cos, fsum, hypot, sin, sqrt


def scalar_projection(overlaps, hidden, phases=None):
    """The overlap row is real in the archived target gauge."""
    if phases is None:
        return sum(c * v for c, v in zip(overlaps, hidden, strict=True))
    return sum(
        c * phase * v for c, phase, v in zip(overlaps, phases, hidden, strict=True)
    )


def scalar_pair(visible, hidden, covector, spectator, alpha):
    """Rotate a projected port, including two initially empty completion channels."""
    size = hypot(*(abs(z) for z in visible))
    weight = fsum(abs(z) ** 2 for z in covector)
    if weight > 1 + 1e-10 or abs(spectator) > 1 + 1e-10:
        raise ValueError("Port projection must be a contraction")
    if size == 0 or weight == 0:
        return list(visible), list(hidden), (0j, 0j)
    q = scalar_projection(covector, hidden)
    phase = q / abs(q) if q else 1
    direction = phase * spectator.conjugate()
    amplitude = spectator * abs(q)
    c, s = cos(alpha), sin(alpha)
    detected = [z * (c + s * amplitude / size) for z in visible]
    delta = (c - 1) * amplitude - s * size
    reservoir = [
        v + delta * direction * a.conjugate()
        for v, a in zip(hidden, covector, strict=True)
    ]
    dark = (
        delta * direction * sqrt(max(0.0, 1 - weight)),
        delta * sqrt(max(0.0, 1 - abs(spectator) ** 2)),
    )
    return detected, reservoir, dark


def cayley_pair(visible, hidden, coupling, strength):
    """Apply (I+i g V/2)(I-i g V/2)^-1 for V=[[0,C],[C^T,0]]."""
    n = len(visible)
    if len(coupling) != n or any(len(row) != len(hidden) for row in coupling):
        raise ValueError("C must map each hidden channel to each visible channel")
    t = strength / 2
    # Eliminate the large hidden block. The remaining real matrix is positive definite.
    lower = [[0.0] * n for _ in visible]
    solved = []
    for i, row in enumerate(coupling):
        for j in range(i + 1):
            gram = fsum(a * b for a, b in zip(row, coupling[j], strict=True))
            entry = (
                (i == j)
                + t * t * gram
                - sum(lower[i][k] * lower[j][k] for k in range(j))
            )
            lower[i][j] = sqrt(entry) if j == i else entry / lower[j][j]
        rhs = 2 * (
            visible[i] + 1j * t * sum(a * v for a, v in zip(row, hidden, strict=True))
        )
        solved.append(
            (rhs - sum(lower[i][j] * solved[j] for j in range(i))) / lower[i][i]
        )
    for i in reversed(range(n)):
        solved[i] = (
            solved[i] - sum(lower[j][i] * solved[j] for j in range(i + 1, n))
        ) / lower[i][i]
    b = [v - z for v, z in zip(solved, visible, strict=True)]
    h = [
        z + 1j * t * sum(coupling[i][j] * solved[i] for i in range(n))
        for j, z in enumerate(hidden)
    ]
    return b, h
