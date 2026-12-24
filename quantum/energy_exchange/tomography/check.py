"""Check data accounting, spectroscopy phase units, tomography signs and finite-grid inversion."""

from pathlib import Path

import numpy as np

from .analyse import GRID, HERE, basis, populations, predictions, timing


def check():
    with np.load(HERE / "data/fig3c_counts.npz") as d:
        for prefix in ["w", "c"]:
            counts, reps = d[prefix + "_count"], d[prefix + "_reps"]
            assert counts.shape == (len(reps), 39, 39, 3, 2)
            assert np.issubdtype(counts.dtype, np.integer)
            assert np.all((counts >= 0) & (counts <= reps[:, None, None, None, None]))
    expected = np.array([0.20, 0.15, 0.65])
    for method in ["Wigner", "characteristic"]:
        b = basis(method, 0.5, 2)
        sign = [1, -1, 1] if method == "Wigner" else [1, 1, 1]
        assert np.allclose(b[19, 19], sign)
        z = GRID[:, None] + 1j * GRID[None, :]
        signal = b @ expected + 0.12 * np.real(z**2) * np.exp(-(abs(z) ** 2))
        avg = np.mean([np.rot90(signal, k) for k in range(4)], axis=0)
        p, residual = populations(b, avg)
        assert max(abs(p - expected)) < 1e-12 and residual < 1e-12
    f, _, edge = timing()
    assert 30 < 500 / f - edge < 33
    q1, p2 = predictions(f, 0)
    assert np.isclose(p2[0], q1[0]) and np.isclose(p2.sum(), 1)
    path = Path(__file__).parent / "results/populations.csv"
    data = np.genfromtxt(path, names=True, delimiter=",", dtype=None, encoding="utf8")
    w = data[data["method"] == "Wigner"]
    np.testing.assert_allclose(w["origin"][1:], [-0.90, 0.76], atol=0.006)
    print(
        "Data ranges, phase, parity, quarter-turn average and known-population recovery passed."
    )


if __name__ == "__main__":
    check()
