"""Transfer a capacity stated in single excitations per second between two circuits."""

import sys
import numpy as np
from .swap_capacity import HERE
from .parallel_reductions import parents
from .science import evidence, verdict


def bare_frequencies(law, k, source_f, measured):
    # For squared current the observed full period includes the mean rate cost.
    if law == "signed" or k == 0:
        return [measured]
    b = k / (2 * source_f**2)
    disc = 1 - 4 * b * measured**2
    if disc < 0:
        return []
    root = np.sqrt(disc)
    low = 2 * measured / (1 + root)
    return [low] if root == 0 else [low, 1 / (b * low)]


def half_period(law, k, source_f, target_f, n):
    f = target_f * np.sqrt(n)
    if law == "signed":
        return 0.5 / f + k / (np.pi * source_f)
    if law == "current":
        return 0.5 / f + k * f / (4 * source_f**2)
    raise ValueError(law)


def compare(records, split, cal, fold):
    raw = np.loadtxt(HERE / "data/swap_counts.csv", delimiter=",", skiprows=1)
    first = {(round(row[0], 4), row[1]): row[2:7].mean() / 200 for row in raw}
    n, t = np.loadtxt(HERE / "data/swap_times.csv", delimiter=",", skiprows=1).T
    keys = {(r["law"], r["k"]) for r in records}
    expected = {("current", 0.0)} | {
        (law, k) for law in ("current", "signed") for k in (0.125, 0.5, 0.75)
    }
    if (
        keys != expected
        or len(records) != len(expected)
        or any((r["split"], r["calibration"]) != (split, cal) for r in records)
    ):
        raise ValueError("Unmatched source training records")
    settings = sorted(
        v["setting"] for v in records[0]["rows"] if v["setting"] not in (0.47, 0.475)
    )
    train = settings[fold::2]
    held = set(settings[1 - fold :: 2])
    if len(settings) != 59 or list(n) != list(range(1, 16)):
        raise ValueError("Incomplete device measurements")
    results = []
    for r in records:
        law, k = r["law"], r["k"]
        source_f = r["coupling_MHz"] / 1000
        se = [
            (p - first[v["setting"], tm]) ** 2
            for v in r["rows"]
            if v["setting"] in train
            for tm, p in zip(v["time_ns"], v["forecast"], strict=True)
        ]
        held_rms = float(
            np.sqrt(
                np.mean([v["mse_by_block"] for v in r["rows"] if v["setting"] in held])
            )
        )
        forecasts = {}
        for rate in (18, 19, 20):
            branches = []
            for f in bare_frequencies(law, k, source_f, rate / 1000):
                prediction = half_period(law, k, source_f, f, n)
                valid = (
                    k * f * np.sqrt(n) < source_f
                    if law == "signed"
                    else np.ones(len(n), bool)
                )
                offset = t[0] - prediction[0]
                branches.append(
                    dict(
                        bare_MHz=1000 * f,
                        full_cycle_monotone=valid.tolist(),
                        programmed_duration_ns=prediction.tolist(),
                        first_pulse_offset_ns=offset,
                        signed_with_offset_ns=(prediction + offset - t).tolist(),
                        signed_zero_offset_ns=(prediction - t).tolist(),
                        held_rms_with_offset_ns=float(
                            np.sqrt(np.mean((prediction[1:] + offset - t[1:]) ** 2))
                        )
                        if valid.all()
                        else None,
                        held_rms_zero_offset_ns=float(
                            np.sqrt(np.mean((prediction[1:] - t[1:]) ** 2))
                        )
                        if valid.all()
                        else None,
                    )
                )
            forecasts[str(rate)] = branches
        results.append(
            dict(
                law=law,
                k=k,
                source_MHz=1000 * source_f,
                source_training_mse=float(np.mean(se)),
                source_held_rms=held_rms,
                forecasts=forecasts,
            )
        )
    selected = {}
    for law in ("signed", "current"):
        pick = min(
            (r for r in results if r["law"] == law or r["k"] == 0),
            key=lambda r: r["source_training_mse"],
        )
        selected[law] = pick["k"]
    return dict(
        training_settings=train,
        selected=selected,
        destination_n=n.tolist(),
        measured_ns=t.tolist(),
        records=results,
    )


if __name__ == "__main__":
    split, cal, fold = sys.argv[1:]
    packets, hashes = parents("swap-capacity")
    evidence(
        "swap-between-devices",
        dict(
            inputs=hashes,
            split=split,
            calibration=cal,
            fold=int(fold),
            **compare(
                [f["swap-capacity.json"] for _, f in packets], split, cal, int(fold)
            ),
        ),
    )
    verdict("diagnostic")
