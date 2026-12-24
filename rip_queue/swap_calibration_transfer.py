"""Choose between two detuning calibrations on settings external to the test fold."""

import sys
import numpy as np
from .parallel_reductions import parents
from .science import evidence, verdict
from .swap_capacity import HERE, laws


def compare(records, split, fold):
    data = np.loadtxt(HERE / "data/swap_counts.csv", delimiter=",", skiprows=1)
    first = {(round(row[0], 4), row[1]): row[2:7].mean() / 200 for row in data}
    calibrations = ("nominal", "shifted")
    hypotheses = [("current", 0.0)] + [
        (law, k) for law in laws for k in (0.125, 0.5, 0.75)
    ]
    runs = {(r["law"], r["k"], r["calibration"]): r for r in records}
    if (
        set(runs) != {(law, k, c) for law, k in hypotheses for c in calibrations}
        or len(runs) != len(records)
        or any(r["split"] != split for r in records)
    ):
        raise ValueError("Incomplete paired calibration experiment")
    settings = sorted(
        set.intersection(*[{row["setting"] for row in r["rows"]} for r in records])
    )
    if len(settings) != 59:
        raise ValueError("Expected 59 settings outside both anchors")
    training, test = settings[fold::2], settings[1 - fold :: 2]
    choices = []
    for law, k in hypotheses:
        scores = {}
        for c in calibrations:
            rows = {v["setting"]: v for v in runs[law, k, c]["rows"]}
            err = [
                [
                    p - first[x, t]
                    for p, t in zip(
                        rows[x]["forecast"], rows[x]["time_ns"], strict=True
                    )
                ]
                for x in training
            ]
            scores[c] = float(np.mean(np.square(err)))
        best = min(scores, key=scores.get)
        by_setting = {r["setting"]: r for r in runs[law, k, best]["rows"]}
        blocks = np.array([by_setting[x]["mse_by_block"] for x in test])
        choices.append(
            dict(
                law=law,
                k=k,
                calibration=best,
                training_mse=scores,
                blocks=blocks.mean(axis=0).tolist(),
                held_rms=float(np.sqrt(blocks.mean())),
            )
        )
    winner = min(choices, key=lambda r: min(r["training_mse"].values()))
    return dict(
        training_settings=training,
        test_settings=test,
        selected=winner,
        uniform=choices[0],
        fixed_hypotheses=choices,
    )


if __name__ == "__main__":
    split, fold = sys.argv[1:]
    packets, hashes = parents("swap-capacity")
    records = [f["swap-capacity.json"] for _, f in packets]
    evidence(
        "swap-calibration-transfer",
        dict(
            split=split,
            fold=int(fold),
            inputs=hashes,
            **compare(records, split, int(fold)),
        ),
    )
    verdict("diagnostic")
