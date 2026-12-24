"""Rephasing of a single-quantum coherence between three separately acquired carriers."""

import argparse
import hashlib
import json
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from .chevrons import HERE, rms, write_csv
from .extract import API, DATASET, download

FREQ = [2867000, 2867400, 2867800]
WAITS = np.array([620, 1250, 1880, 2510, 3740])


def extract(folder, out):
    folder.mkdir(exist_ok=True, parents=True)
    metadata = folder / "version.json"
    if not metadata.exists():
        download(API + DATASET, metadata)
    fs = json.loads(metadata.read_text())["data"]["files"]
    files = [
        f["dataFile"]
        for f in fs
        if re.fullmatch(r"\d+_(2867000|2867400|2867800)(-\d+)?\.csv", f["label"])
    ]

    def read(record):
        src = folder / record["filename"]
        if not src.exists():
            download(API + "access/datafile/" + str(record["id"]), src)
        assert hashlib.md5(src.read_bytes()).hexdigest() == record["md5"]
        t, w, y, f, v = np.loadtxt(
            src, delimiter=",", skiprows=1, usecols=(1, 2, 3, 4, 5)
        ).T
        assert np.all(f == f[0]) and np.all(v == v[0])
        times = np.arange(50, 2000, 5)
        signal = []
        for wait in WAITS:
            mask = (w == wait) & (t < 2000)
            np.testing.assert_array_equal(t[mask], times)
            signal.append(y[mask])
        late = (w >= 4010) & (t < 2000)
        np.testing.assert_array_equal(np.unique(w[late]), np.arange(4010, 4971, 30))
        np.testing.assert_array_equal(t[late], np.repeat(times, 33))
        background = y[late].reshape(len(times), 33).mean(axis=1)
        return (record["id"], int(f[0]), float(v[0]), np.array(signal), background)

    with ThreadPoolExecutor(5) as pool:
        records = list(pool.map(read, files))
    ids, fs, vs, ys, bgs = zip(*sorted(records))
    np.savez_compressed(
        out,
        ids=ids,
        freq_khz=fs,
        volts=vs,
        signal=ys,
        late_mean=bgs,
        pulse_ns=np.arange(50, 2000, 5),
        wait_ns=WAITS,
    )


def run(out):
    data = np.load(HERE / "rephasing.npz")
    t = data["pulse_ns"]
    rows = []
    for v in np.unique(data["volts"]):
        group = [
            data["signal"][(data["volts"] == v) & (data["freq_khz"] == f)] for f in FREQ
        ]
        if min(map(len, group)) == 0:
            continue
        low, mid, high = [g.mean(axis=0) for g in group]
        for j, wait in enumerate(WAITS):
            for window, mask in [
                ("short", t <= 150),
                ("medium", (t > 150) & (t <= 500)),
                ("full", t <= 1995),
            ]:
                row = {
                    "volts": v,
                    "wait_ns": wait,
                    "window": window,
                    "low_n": len(group[0]),
                    "mid_n": len(group[1]),
                    "high_n": len(group[2]),
                }
                for label, p, g in [("low", low, group[0]), ("mid", mid, group[1])]:
                    e = (p[j] - high[j])[mask]
                    bg = data["late_mean"]
                    freq = FREQ[0] if label == "low" else FREQ[1]
                    source_bg = bg[(data["volts"] == v) & (data["freq_khz"] == freq)][
                        :, mask
                    ]
                    target_bg = bg[
                        (data["volts"] == v) & (data["freq_khz"] == FREQ[2])
                    ][:, mask]
                    target_dynamic = high[j, mask] - target_bg.mean(axis=0)
                    dynamic = e - source_bg.mean(axis=0) + target_bg.mean(axis=0)
                    row["no_fringe_shape"] = rms(target_dynamic - target_dynamic.mean())
                    row[label + "_late_subtracted"] = rms(dynamic)
                    row[label + "_late_subtracted_shape"] = rms(
                        dynamic - dynamic.mean()
                    )
                    if len(g) > 1:
                        sampled = g[:, j, mask] - source_bg
                        variance = np.var(
                            sampled - sampled.mean(axis=1, keepdims=True),
                            axis=0,
                            ddof=1,
                        )
                        row[label + "_corrected_late_shape_mse"] = float(
                            np.var(dynamic) - variance.mean() / len(g)
                        )
                    else:
                        row[label + "_corrected_late_shape_mse"] = ""
                    row[label + "_rms"] = rms(e)
                    row[label + "_shape"] = rms(e - e.mean())
                    # Conditional on the measured upper target, remove sampling variance
                    # of the other carrier's mean, when replicated.
                    if len(g) > 1:
                        yy = g[:, j, mask]
                        yy = yy - yy.mean(axis=1, keepdims=True)
                        correction = np.var(yy, axis=0, ddof=1).mean() / len(g)
                        row[label + "_corrected_shape_mse"] = float(
                            np.var(e) - correction
                        )
                    else:
                        row[label + "_corrected_shape_mse"] = ""
                rows.append(row)
    write_csv(out / "phase_scores.csv", rows)
    for wait in WAITS:
        rr = [r for r in rows if r["wait_ns"] == wait and r["window"] == "short"]
        print(
            wait,
            len(rr),
            [(r["volts"], r["low_n"], r["mid_n"], r["high_n"]) for r in rr]
            if wait == 1250
            else "",
            [
                (k, round(rms(np.array([r[k] for r in rr])), 1))
                for k in ["low_shape", "mid_shape"]
            ],
        )
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extract", type=Path)
    parser.add_argument("--data-out", type=Path, default=HERE / "rephasing.npz")
    parser.add_argument("--out", type=Path, default=Path("build/diamond-detuning"))
    args = parser.parse_args()
    if args.extract:
        extract(args.extract, args.data_out)
    else:
        args.out.mkdir(exist_ok=True, parents=True)
        run(args.out)
