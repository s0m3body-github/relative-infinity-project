"""Can distortion of the detected waveform mimic a clock sensitive to current direction?"""

import sys
import numpy as np
from .parallel_reductions import parents
from .science import evidence, verdict
from .swap_capacity import HERE


def harmonics(phase, visibility):
    return np.sqrt(visibility) * np.stack((np.sin(phase), np.sin(2 * phase)), axis=-1)


def compare(records, split, cal, fold):
    by_k = {r["k"]: r for r in records}
    if (
        set(by_k) != {0.0, 0.125, 0.5, 0.75}
        or len(records) != 4
        or any(
            r["split"] != split
            or r["calibration"] != cal
            or (r["law"] != "signed" and r["k"] != 0)
            for r in records
        )
    ):
        raise ValueError("Missing matched signed-clock forecasts")
    base = by_k[0.0]
    data = np.loadtxt(HERE / "data/swap_counts.csv", delimiter=",", skiprows=1)
    t = np.unique(data[:, 1])
    shots = {
        x: d[:, 2:] / 200
        for x in set(data[:, 0].round(4))
        for d in [data[data[:, 0].round(4) == x]]
    }
    held = np.isin(t, base["rows"][0]["time_ns"])
    settings = sorted(
        r["setting"] for r in base["rows"] if r["setting"] not in (0.47, 0.475)
    )
    design = np.column_stack((np.ones(len(t)), t / 1000))
    if len(settings) != 59 or held.sum() != 25:
        raise ValueError("Inconsistent held detector settings")
    train = settings[fold::2]
    test = settings[1 - fold :: 2]
    predictions = {
        k: {r["setting"]: np.array(r["forecast"]) for r in v["rows"]}
        for k, v in by_k.items()
    }
    terms = {}
    for row in base["rows"]:
        x = row["setting"]
        f = np.hypot(base["coupling_MHz"], row["detuning_MHz"])
        visibility = (base["coupling_MHz"] / f) ** 2
        phase = 2 * np.pi * f * (t + base["delay_ns"]) / 1000
        basis = visibility * np.exp(-t[:, None] / 1500) * harmonics(phase, visibility)
        # Refit the same per-setting linear background on its original durations.
        terms[x] = (
            basis - design @ np.linalg.lstsq(design[~held], basis[~held], rcond=None)[0]
        )[held]
    truth = lambda x: shots[x][held, :5].mean(axis=1)

    def evaluate(predict):
        err = np.array([predict(x)[:, None] - shots[x][held, 5:] for x in test])
        return dict(
            rms=float(np.sqrt((err**2).mean())),
            mse_by_block=(err**2).mean(axis=(0, 1)).tolist(),
        )

    out = {"uniform": evaluate(lambda x: predictions[0.0][x])}
    k = min(
        (0.125, 0.5, 0.75),
        key=lambda k: np.mean([(predictions[k][x] - truth(x)) ** 2 for x in train]),
    )
    out["signed_clock"] = dict(k=k, **evaluate(lambda x: predictions[k][x]))
    rhs = np.concatenate([truth(x) - predictions[0.0][x] for x in train])
    for name, m in [
        ("quadrature", [[1], [0]]),
        ("second_harmonic", [[0], [1]]),
        ("signed_tangent", [[1], [-0.5]]),
        ("free_harmonics", np.eye(2)),
    ]:
        matrix = np.array(m)
        a = np.linalg.lstsq(
            np.vstack([terms[x] @ matrix for x in train]), rhs, rcond=None
        )[0]
        coeff = matrix @ a
        out[name] = dict(
            weights=coeff.tolist(),
            **evaluate(lambda x: predictions[0.0][x] + terms[x] @ coeff),
        )
    return dict(train=train, test=test, results=out)


if __name__ == "__main__":
    split, cal, fold = sys.argv[1:]
    packets, hashes = parents("swap-capacity")
    records = [f["swap-capacity.json"] for _, f in packets]
    evidence(
        "swap-waveform",
        dict(
            inputs=hashes,
            split=split,
            calibration=cal,
            fold=int(fold),
            **compare(records, split, cal, int(fold)),
        ),
    )
    verdict("diagnostic")
