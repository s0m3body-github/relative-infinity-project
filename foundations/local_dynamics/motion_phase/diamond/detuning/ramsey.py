"""Forecast Vetter's three D-Ramsey scans from programmed detuning and early contrast."""

import argparse
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, minimize_scalar

from .chevrons import HERE, rms, write_csv


def waveform(t, freq, decay):
    phase = 2 * np.pi * t * freq
    return np.column_stack(
        (
            np.ones(len(t)),
            np.exp(-decay * t) * np.cos(phase),
            np.exp(-decay * t) * np.sin(phase),
        )
    )


def fit(t, y, se, fixed):
    def linear(freq, decay):
        x = waveform(t, freq, decay)
        c = np.linalg.lstsq(x / se[:, None], y / se, rcond=None)[0]
        return c, (x @ c - y) / se

    def objective(a):
        return linear(*a)[1]

    if fixed:
        q = minimize_scalar(
            lambda d: np.sum(linear(8, d)[1] ** 2), bounds=(0, 8), method="bounded"
        )
        f, d = 8.0, q.x
    else:
        fs = np.linspace(6, 10, 161)
        peaks = sorted(fs, key=lambda f: np.sum(linear(f, 0)[1] ** 2))[:6]
        opts = [
            least_squares(objective, [f, 0.3], bounds=([6, 0], [10, 8])) for f in peaks
        ]
        f, d = min(opts, key=lambda x: x.cost).x
    c, _ = linear(f, d)
    return f, d, c


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    a = np.genfromtxt(
        HERE / "vetter.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
    scores = []
    pairs = []
    for protocol in sorted(set(a["protocol"])):
        g = a[a["protocol"] == protocol]
        t, y, bar = (
            g[k] for k in ["separation_us", "displayed_fluorescence", "plotted_error"]
        )
        se = np.where(np.isfinite(bar), bar, 1.0)
        assert len(t) == 100 and np.all(np.diff(t) > 0)
        e = slice(0, 50)
        h = slice(50, None)
        for tag in ["constant", "nominal", "early_frequency", "all_frequency"]:
            if tag == "constant":
                f, d = 0.0, 0.0
                pred = np.full(100, np.average(y[e], weights=1 / se[e] ** 2))
            else:
                tr = slice(None) if tag == "all_frequency" else e
                f, d, c = fit(t[tr], y[tr], se[tr], tag == "nominal")
                pred = waveform(t, f, d) @ c
            scores.append(
                {
                    "protocol": protocol,
                    "law": tag,
                    "mhz": f,
                    "decay_per_us": d,
                    "late_rms": rms(pred[h] - y[h]),
                    "late_bias": float((pred[h] - y[h]).mean()),
                    "late_bar_rms": rms((pred[h] - y[h]) / se[h])
                    if np.isfinite(bar).all()
                    else "",
                }
            )
            if tag != "all_frequency":
                for ti, yi, pi in zip(t[h], y[h], pred[h]):
                    pairs.append(
                        {
                            "protocol": protocol,
                            "law": tag,
                            "separation_us": ti,
                            "measured": yi,
                            "predicted": pi,
                            "residual": pi - yi,
                        }
                    )
        # Descriptive frequency stability across ten adjacent omitted data blocks.
        freq = [
            fit(np.delete(t, i), np.delete(y, i), np.delete(se, i), False)[0]
            for i in np.array_split(np.arange(100), 10)
        ]
        scores[-1]["frequency_block_se"] = np.sqrt(
            9 / 10 * np.sum((freq - np.mean(freq)) ** 2)
        )
    for row in scores:
        row.setdefault("frequency_block_se", "")
    write_csv(out / "ramsey_scores.csv", scores)
    write_csv(out / "ramsey_forecasts.csv", pairs)
    for r in scores:
        print(
            r["protocol"],
            r["law"],
            round(r["mhz"], 5),
            round(r["late_rms"], 5),
            r["frequency_block_se"],
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/diamond-detuning"))
    run(parser.parse_args().out)
