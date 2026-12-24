"""Exact invariant for the three archived effective basis-state inputs."""

from fractions import Fraction as F
from statistics import mean
from .. import records, uncertainty


def det(a, b, c):
    return sum(
        a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3])
        for i in range(3)
    )


def invariant():
    rows = records.calibrated()
    basis = []
    for s in records.STATES[:3]:
        z = rows[records.folder(s, "initial")]
        p, coherence = records.components({k: mean(v) for k, v in z.items()}, "initial")
        assert not coherence
        basis.append(p)
    one = [F(1, 3)] * 3
    denom = det(*basis)
    weights = []
    for i in range(3):
        q = basis.copy()
        q[i] = one
        weights.append(det(*q) / denom)
    assert all(w > 0 for w in weights) and sum(weights) == 1
    assert [sum(w * p[i] for w, p in zip(weights, basis)) for i in range(3)] == one
    controls = [rows[records.folder(s, "plain")] for s in records.STATES[:3]]
    errs = [uncertainty.echo_errors(r) for r in controls]
    result = {}
    for k in controls[0]:
        obs = sum(w * mean(v[k]) for w, v in zip(weights, controls))
        allowance = sum(w * e[k] for w, e in zip(weights, errs))
        result[k] = obs, allowance
    return weights, result


if __name__ == "__main__":
    w, results = invariant()
    print("basis probabilities", list(map(float, w)))
    for k, (y, b) in results.items():
        print(k, float(y), float(b), float(abs(y) / b))
