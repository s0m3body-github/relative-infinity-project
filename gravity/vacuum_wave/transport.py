"""First variation of ordered parallel transport on a closed physical path."""

from itertools import combinations, pairwise

import numpy as np

from .mesh import PAIRS

BASE = np.array([0.1131, 0.1731, 0.2713, 0.3617])
DURATION = 0.1613
ARMS = (np.array([0, 0.131, 0.087, 0]), np.array([0, -0.071, 0.143, 0]))
AXES = np.eye(4)
PLANES = np.array(
    list(AXES) + [AXES[i] - AXES[j] for i, j in combinations(range(4), 2)]
)


def segment_cells(start, end):
    cut = [0.0, 1.0]
    for a, b in zip(PLANES @ start, PLANES @ end):
        if abs(b - a) < 1e-12:
            continue
        for level in range(int(np.floor(min(a, b))) + 1, int(np.ceil(max(a, b)))):
            fraction = (level - a) / (b - a)
            if 1e-12 < fraction < 1 - 1e-12:
                cut.append(fraction)
    cut = np.unique(np.round(cut, 13))
    for l, r in pairwise(cut):
        midpoint = start + ((l + r) / 2) * (end - start)
        origin = np.floor(midpoint).astype(int)
        yield tuple(origin), tuple(np.argsort(-(midpoint - origin)))


def path_cells(patch, n, arm, base=BASE, duration=DURATION):
    up = np.array([duration, 0, 0, 0])
    points = [
        p @ patch.frame.T @ patch.inverse_basis * n
        for p in (base, base + arm, base + arm + up, base + up, base)
    ]
    visited = []
    for a, b in pairwise(points):
        for state in segment_cells(a, b):
            if not visited or state != visited[-1]:
                visited.append(state)
    assert visited[0] == visited[-1]
    return visited


def record(
    patch,
    strips,
    n,
    arm,
    base=BASE,
    duration=DURATION,
    finite_amplitude=None,
    *,
    mode=(0, 0, 1),
    screen_axes=None,
):
    path = path_cells(patch, n, arm, base, duration)
    metrics = []
    vertices = []
    theta = 2 * np.pi / n
    for origin, order in path:
        cell = patch.cells[order]
        if mode == (0, 0, 1):
            offsets = origin[3] + cell.z
        else:
            offsets = (cell.vertices[[a for a, _ in PAIRS], 1:] + origin[1:]) @ mode
        values = strips[origin[0]][cell.slots] * np.exp(1j * theta * offsets)
        metrics.append(np.einsum("e,eij->ij", values, cell.metric_basis))
        vertices.append(set(map(tuple, cell.vertices + origin)))
    tangent = patch.inverse_basis.T @ patch.frame[:, 0]
    result = np.zeros(4, complex)
    finite_tangent = tangent.copy()
    jumps = []
    for i in range(len(path) - 1):
        common = np.array(sorted(vertices[i] & vertices[i + 1]))
        assert common.shape == (4, 4), (path[i], path[i + 1])
        face = common[1:] - common[0]
        normal = np.linalg.svd(face)[2][
            -1
        ]  # Euclidean unit covector, no physical normalization
        change = metrics[i + 1] - metrics[i]
        m = change @ normal - normal * (normal @ change @ normal) / 2
        jumps.append(np.max(abs(change - np.outer(normal, m) - np.outer(m, normal))))
        result -= patch.inverse_metric @ m * (normal @ tangent)
        if finite_amplitude is not None:
            left = patch.metric + finite_amplitude * metrics[i].real
            right = patch.metric + finite_amplitude * metrics[i + 1].real
            nl = np.linalg.solve(left, normal)
            nr = np.linalg.solve(right, normal)
            sl, sr = normal @ nl, normal @ nr
            assert sl * sr > 0
            transport = np.eye(4) + np.outer(np.sqrt(sl / sr) * nr - nl, normal) / sl
            assert np.max(abs(transport.T @ right @ transport - left)) < 1e-10
            finite_tangent = transport @ finite_tangent
    if finite_amplitude is not None:
        result = finite_tangent - tangent
    rest = np.linalg.solve(patch.frame, patch.basis.T @ result)
    screen = rest[1:3] if screen_axes is None else screen_axes @ rest[1:]
    return screen, max(jumps)


def benchmark(arm, pol, base=BASE, duration=DURATION):
    phase = np.exp(2j * np.pi * (base[3] - base[0]))
    coefficient = -1j * np.pi * phase * np.expm1(-2j * np.pi * duration)
    x, y = arm[1:3]
    return coefficient * np.array([x, -y] if pol == "plus" else [y, x])
