"""Fit one effective detection gain on the first half, then forecast late losses."""

import argparse
from pathlib import Path
import numpy as np
from .analysis import write
from .shots import archive, estimates, forecasts, summary


def endpoints(t, bits, method, pooled=False):
    """Use only the supplied training prefix, including its zero-pulse control."""
    m, site, pool, _ = estimates(bits, 0.0, 1.0)
    a = m[0]
    # E[y_i²] from independent repetitions at the same site, averaged over sites.
    second = m - (pool if pooled else site) / 4
    constant = 4 * m - 3 * a
    coefficient = 4 * (second - 2 * a * m + a * a)
    inputs = np.flatnonzero(t <= t[-1] / 2)
    records = []
    for j in np.flatnonzero(t > t[-1] / 2):
        doubled = 2 * t[inputs]
        if method == "closest":
            i = inputs[np.argmin(abs(doubled - t[j]))]
            if abs(2 * t[i] - t[j]) > 0.005:
                continue
            c, k = constant[i], coefficient[i]
        else:
            if t[j] > doubled[-1]:
                continue
            c = np.interp(t[j], doubled, constant[inputs])
            k = np.interp(t[j], doubled, coefficient[inputs])
        records.append((t[j], k, c - m[j]))
    k, residual = np.array(records)[:, 1:].T
    # Unconstrained. Out-of-range estimates would challenge the readout interpretation.
    inv_gain = np.dot(k, residual) / np.dot(k, k)
    return a, 1 / inv_gain, [r[0] for r in records]


def estimate(t, b, method):
    early = t <= t[-1] / 2
    low, gain, used = endpoints(t[early], b[early], method)
    rows = forecasts(t, b, low, gain)
    _, pg, _ = endpoints(t[early], b[early], method, pooled=True)
    own = forecasts(t, b, low, pg)
    for r, o in zip(rows, own):
        r.update(pool_own=o["pooled"], interp_pool_own=o["interp_pool"])
    close = [r for r in rows if abs(r["mismatch_us"]) <= 0.005]
    interp = [r for r in rows if r["interpolated"] is not None]
    controls = []
    for group, point, pool in (
        (close, "resolved", "pool_own"),
        (interp, "interpolated", "interp_pool_own"),
    ):

        def rms(key):
            return np.sqrt(
                np.mean(
                    [((r[key] if key else 0.5) - r["measured"]) ** 2 for r in group]
                )
            )

        controls.extend(
            [rms(pool), rms(None), rms(point) - rms(None), rms(point) - rms(pool)]
        )
    return np.r_[low, low + gain, summary(rows), low + pg, controls], rows, used


def run(out):
    t, b = archive()
    out.mkdir(parents=True, exist_ok=True)
    for method in ("closest", "interpolated"):
        stats, rows, used = estimate(t, b, method)
        replicates = np.array(
            [estimate(t, np.delete(b, j, axis=1), method)[0] for j in range(26)]
        )
        se = np.sqrt(25 / 26 * ((replicates - replicates.mean(0)) ** 2).sum(0))
        labels = (
            "zero_loss",
            "upper_loss",
            "close_bias",
            "close_rms",
            "close_pooled_same_gain_rms",
            "late_bias",
            "late_rms",
            "late_pooled_same_gain_rms",
            "pooled_upper_loss",
            "close_pooled_own_rms",
            "close_flat_rms",
            "close_minus_flat_rms",
            "close_minus_pooled_rms",
            "late_pooled_own_rms",
            "late_flat_rms",
            "late_minus_flat_rms",
            "late_minus_pooled_rms",
        )
        write(
            out / ("kim_summary_" + method + ".csv"),
            [
                dict(statistic=k, estimate=v, jackknife_se=e)
                for k, v, e in zip(labels, stats, se, strict=True)
            ],
        )
        print(
            method,
            "early target times",
            used,
            labels,
            np.round(stats, 4),
            "SE",
            np.round(se, 4),
        )
        for r in rows:
            r.update(early_offset=stats[0], early_top=stats[1], top_se=se[1])
        write(out / ("kim_early_" + method + ".csv"), rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/pulse-doubling"))
    run(p.parse_args().out)
