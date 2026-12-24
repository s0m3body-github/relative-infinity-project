"""Estimate local second moments from distinct camera shots at the first duration."""

import argparse
from math import pi, sqrt
from statistics import mean
from pathlib import Path
import numpy as np

from .analysis import HERE, table, write


def archive():
    # Keep repeat index aligned across times and sites for the cluster jackknife.
    a = table(HERE / "kim.csv")
    times = sorted({float(r["time_us"]) for r in a})
    bits = np.empty((len(times), 26, 23, 2), dtype=bool)
    for r in a:
        i, j = times.index(float(r["time_us"])), int(r["repeat"])
        for k, key in enumerate(("loaded_bits", "recaptured_bits")):
            bits[i, j, :, k] = (int(r[key]) >> np.arange(23)) & 1
    return np.array(times), bits


def estimates(bits, offset, gain):
    loaded = bits[:, :, :, 0]
    lost = loaded & ~bits[:, :, :, 1]
    n = loaded.sum(1)
    if n.min() < 2:
        raise ValueError("At least two loaded replicates per site are needed")
    p = lost.sum(1) / n
    # Conditional on loading, k(k−1)/[n(n−1)] estimates the square of a site's mean.
    v = p * (1 - p) / (n - 1)
    x = (p - offset) / gain
    resolved = offset + gain * (4 * (x * (1 - x) + v / gain**2)).mean(1)
    naive = offset + gain * (4 * x * (1 - x)).mean(1)
    # Different sites recorded in the same camera frame can be correlated.
    # Form every pair of sites using only *distinct* repetitions in its product.
    li = loaded.astype(int)
    ki = lost.astype(int)
    k = ki.sum(1)
    pairs = n[:, :, None] * n[:, None, :] - li.transpose(0, 2, 1) @ li
    products = k[:, :, None] * k[:, None, :] - ki.transpose(0, 2, 1) @ ki
    if np.min(pairs) < 1:
        raise ValueError("No distinct loaded pair")
    mean_squared = (products / pairs).mean(axis=(1, 2))
    mu = p.mean(1)
    pooled = (
        offset
        + 4 * (mu - offset)
        - 4 * (mean_squared - 2 * offset * mu + offset**2) / gain
    )
    return p.mean(1), resolved, pooled, naive


def forecasts(times, bits, offset=0.0, gain=1.0):
    obs, site, pool, naive = estimates(bits, offset, gain)
    early = np.flatnonzero(times <= times[-1] / 2)
    rows = []
    for j in np.flatnonzero(times > times[-1] / 2):
        i = early[np.argmin(abs(2 * times[early] - times[j]))]
        delta = times[j] - 2 * times[i]
        row = dict(
            first_us=times[i],
            target_us=times[j],
            mismatch_us=delta,
            measured=obs[j],
            resolved=site[i],
            pooled=pool[i],
            uncorrected=naive[i],
            residual=site[i] - obs[j],
            pooled_residual=pool[i] - obs[j],
            timing_allowance=min(1.0, pi * 2 * abs(delta)) * gain,
            between_site_variance=(pool[i] - site[i]) / (4 * gain),
        )
        # Interpolate two calibration forecasts to the actual held-out target.
        right = np.searchsorted(2 * times[early], times[j])
        if 0 < right < len(early):
            l, r = early[right - 1], early[right]
            frac = (times[j] - 2 * times[l]) / (2 * (times[r] - times[l]))
            row.update(
                interpolated=(1 - frac) * site[l] + frac * site[r],
                interp_pool=(1 - frac) * pool[l] + frac * pool[r],
                interp_allowance=min(
                    1.0,
                    (2 * pi) ** 2
                    * (times[j] - 2 * times[l])
                    * (2 * times[r] - times[j]),
                )
                * gain,
            )
        else:
            row.update(interpolated=None, interp_pool=None, interp_allowance=None)
        rows.append(row)
    return rows


def summary(rows):
    close = [r for r in rows if abs(r["mismatch_us"]) <= 0.005]
    interp = [r for r in rows if r["interpolated"] is not None]

    def metrics(subset, a, b):
        e = np.array([r[a] - r["measured"] for r in subset])
        q = np.array([r[b] - r["measured"] for r in subset])
        return (np.mean(e), np.sqrt(np.mean(e**2)), np.sqrt(np.mean(q**2)))

    return np.array(
        [
            *metrics(close, "resolved", "pooled"),
            *metrics(interp, "interpolated", "interp_pool"),
        ]
    )


def analyse(out):
    t, b = archive()
    out.mkdir(parents=True, exist_ok=True)
    for name, offset, gain in (
        ("unit", 0, 1),
        ("zero", None, None),
        ("decay", None, None),
        ("decay_low", None, None),
        ("decay_high", None, None),
    ):

        def forecast(arr):
            z = arr[0, :, :, 0]
            intercept = (
                offset
                if offset is not None
                else ((z & ~arr[0, :, :, 1]).sum(0) / z.sum(0)).mean()
            )
            slope = (
                gain
                if gain is not None
                else {"zero": 1, "decay": 0.88, "decay_low": 0.82, "decay_high": 0.91}[
                    name
                ]
                - intercept
            )
            return forecasts(t, arr, intercept, slope)

        rows = forecast(b)
        leave = [forecast(np.delete(b, j, axis=1)) for j in range(26)]

        def se(x):
            return np.sqrt(25 / 26 * np.sum((x - np.mean(x, axis=0)) ** 2, axis=0))

        errors = se(np.array([[r["residual"] for r in a] for a in leave]))
        vse = se(np.array([[r["between_site_variance"] for r in a] for a in leave]))
        for r, e, v in zip(rows, errors, vse):
            r["jackknife_se"] = e
            r["variance_se"] = v
        write(out / ("kim_" + name + ".csv"), rows)
        stats = summary(rows)
        print(
            name,
            "close mean/RMS/pooled RMS, interpolated mean/RMS/pooled RMS",
            np.round(stats, 4),
            "jackknife SE",
            np.round(se(np.array([summary(a) for a in leave])), 4),
        )
        for r in rows:
            if abs(r["mismatch_us"]) <= 0.005:
                print(
                    " close",
                    *[
                        round(r[k], 5)
                        for k in (
                            "first_us",
                            "target_us",
                            "mismatch_us",
                            "measured",
                            "resolved",
                            "pooled",
                            "residual",
                            "jackknife_se",
                            "timing_allowance",
                        )
                    ]
                )
    print("Zero-pulse mean loss", estimates(b, 0, 1)[0][0])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/pulse-doubling"))
    analyse(p.parse_args().out)
