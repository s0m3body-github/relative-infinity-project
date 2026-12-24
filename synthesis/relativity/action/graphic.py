"""Read the three vector marker series per dataset in Singha Figure 2."""

import hashlib
import re
import subprocess
import numpy as np
from . import singha, tracks as t, weighting as w

CACHE = t.BUILD / "figure2.npz"


def extract():
    if hashlib.sha256(singha.SOURCE.read_bytes()).hexdigest() != singha.SHA:
        raise ValueError("unexpected paper")
    body = subprocess.check_output(
        ["qpdf", "--show-object=1050", "--filtered-stream-data", str(singha.SOURCE)]
    ).decode()
    # Recover the tick spacing from centered, equally wide labels.
    ticks = np.array(re.findall(r"^1 0 -0 1 ([\d.]+) 31.68625 cm$", body, re.M), float)
    dx = np.mean(np.diff(ticks))
    np.testing.assert_allclose(np.diff(ticks), dx, atol=2e-10, rtol=0.0)
    assert len(ticks) == 7 and "[ (57500) ] TJ" in body
    x = ticks[0] + 15.8984375
    np.testing.assert_allclose(x, 97.100339, rtol=0, atol=5.0e-7)
    np.testing.assert_allclose(
        [169.845217, 318.123478],
        46.28 + np.array([500, 1100]) * 284.2 / 1150,
        rtol=0,
        atol=5.0e-7,
    )
    assert "67.16 169.845217 m" in body and "67.16 318.123478 m" in body

    def series(i):
        matches = re.findall(
            r"^1 0 0 1 (\S+) (\S+) cm /M" + str(i) + r" Do$", body, re.M
        )
        return np.cumsum(np.array(matches, float), axis=0)

    out = {}
    for i, (tag, n) in enumerate(
        zip(("earlier", "meerL", "meerS", "laterGBT"), (23627, 2183, 4340, 1242))
    ):
        bottom, top, center = series(2 * i), series(2 * i + 1), series(i + 8)
        assert center.shape == (n, 2) and np.all(top[:, 1] > bottom[:, 1])
        np.testing.assert_allclose((bottom + top) / 2, center, atol=2.0e-8, rtol=0.0)
        np.testing.assert_allclose(bottom[:, 0], top[:, 0], atol=2.0e-8, rtol=0.0)
        dates = 57500 + (center[:, 0] - x) * 500 / dx
        residual = (center[:, 1] - 46.28) * 1150 / 284.2 - 500
        error = (top[:, 1] - bottom[:, 1]) * 575 / 284.2
        out[tag] = np.column_stack([dates, residual, error])
    return out


def tcb():
    bat = np.load(t.BUILD / "barycentric.npy")
    lb = 1.550519768e-8
    return bat + ((bat - 43144.0003725) * lb + 6.55e-5 / 86400) / (1 - lb)


def associate(data, bat, s, group, window=0.005):
    # Match the time and the error interval allowed by four printed decimals.
    # The central residual does not select the row.
    time, _, error = data.T
    f, q = w.noise(group)
    low = np.hypot(s * (f - 0.00005), q * 10**-0.00005) * 1e6 - 3e-6
    high = np.hypot(s * (f + 0.00005), q * 10**0.00005) * 1e6 + 3e-6
    order = bat.argsort()
    lo = np.searchsorted(bat[order], time - window / 86400)
    hi = np.searchsorted(bat[order], time + window / 86400)
    result = []
    for a, b, e in zip(lo, hi, error):
        rows = order[a:b]
        hit = rows[(e >= low[rows]) & (e <= high[rows])]
        if len(hit) != 1:
            raise ValueError("ambiguous time or error bar")
        result.append(hit[0])
    return np.array(result)


def distinct(rows):
    # Collapse numerical copies only when all three plotted values agree.
    order = np.argsort(rows[:, 0], kind="stable")
    keep = np.ones(len(rows), bool)
    for k, i in enumerate(order):
        for j in order[k + 1 :]:
            if (rows[j, 0] - rows[i, 0]) * 86400 > 0.01:
                break
            if max(abs(rows[i, 1:] - rows[j, 1:])) < 1e-6:
                keep[max(i, j)] = False
    return np.flatnonzero(keep)


def prepare():
    data = extract()
    with np.load(t.BUILD / "arrivals.npz") as a:
        bat = tcb()
        index = associate(data["earlier"], bat, a["sigma"], a["group"])
    for k, rows in data.items():
        i = distinct(rows)
        print(
            k,
            len(rows),
            len(i),
            min(rows[:, 0]),
            max(rows[:, 0]),
            np.median(rows[:, 2]),
        )
        if k == "earlier":
            assert len(i) == len(np.unique(index)) == len(np.unique(index[i])) == 17211
            print("difference in ms", max(abs(rows[:, 0] - bat[index])) * 86400000)
            for x in rows.T[1:]:
                sort = index.argsort()
                assert np.max(abs(np.diff(x[sort])[np.diff(index[sort]) == 0])) < 1e-6
    np.savez(CACHE, index=index, **data)


if __name__ == "__main__":
    prepare()
