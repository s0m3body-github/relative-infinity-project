"""Effects of spin and dispersion on the same six-year experiment."""

from functools import lru_cache
import numpy as np
from . import tracks as t

OUTPUT = t.HERE / "spectra.npz"
EPOCH = 60000.104420185
F = np.array([-4.1e-27, -1.07e-33, -1.68e-41])
DM = np.array([-0.0168, -0.0053])


def variations(a):
    f0, f1, dm = a["d"][:, [list(a["names"]).index(k) for k in ("F0", "F1", "DM")]].T
    # F1 / F0 derivative ratio recovers emission time since the old PEPOCH.
    elapsed = 2 * f1 / f0
    s = elapsed + (58499 - EPOCH) * 86400
    yr = s / (365.25 * 86400)
    spin = (-elapsed / f0) ** -1
    return -np.column_stack((s**3 / 6, s**4 / 24, s**5 / 120)) * spin[
        :, None
    ], np.column_stack((dm * yr, dm * yr**2 / 2))


def settings(a):
    spin, dm = variations(a)
    g = a["group"]
    col = a["d"][:, list(a["names"]).index("DM")]
    # Exclude virtually monochromatic receivers from separate DM offsets.
    offsets = np.column_stack(
        [
            col * (g == k)
            for k in np.unique(g)
            if np.ptp(col[g == k]) > 0.01 * np.mean(col[g == k])
        ]
    )
    print("offsets", offsets.shape[1])
    smooth = np.column_stack((spin, dm))
    yield "spin", spin, None
    yield "dispersion", dm, None
    yield "offset", offsets, None
    yield "smooth", smooth, None
    yield "combined", np.column_stack((smooth, offsets)), None
    yield "printed", offsets, spin @ F + dm @ DM
    yield "fixed_dm", np.column_stack((spin, offsets)), dm @ DM
    yield "fixed_spin", np.column_stack((dm, offsets)), spin @ F


@lru_cache(maxsize=1)
def load():
    groups = {}
    with np.load(OUTPUT) as z:
        for label in z.files:
            key, case = label.split("/")
            groups.setdefault(key, {})[case] = z[label]
    return groups


if __name__ == "__main__":
    with np.load(t.BUILD / "arrivals.npz") as data:
        a = dict(data)
    compressed = {}
    for name, extra, delay in settings(a):
        print(name)
        for k, r in t.compress(a, extra, delay).items():
            compressed[name + "/" + k] = r
    if OUTPUT.exists():
        with np.load(OUTPUT) as z:
            assert set(z.files) == set(compressed)
            for k, r in compressed.items():
                np.testing.assert_allclose(r.T @ r, z[k].T @ z[k], atol=1e-6, rtol=1e-6)
    else:
        np.savez_compressed(OUTPUT, **compressed)
