"""Paired omitted-shot and omitted-duration comparisons with uniform progress."""

import sys

import numpy as np

from .parallel_reductions import parents
from .science import evidence, verdict
from .swap_capacity import laws


def score(records):
    (base,) = [r for r in records if r["k"] == 0.0]
    expected = {(law, k) for law in laws for k in (0.125, 0.5, 0.75)} | {
        ("current", 0.0)
    }
    if {(r["law"], r["k"]) for r in records} != expected or len(records) != len(
        expected
    ):
        raise ValueError("Missing or repeated swap hypothesis")

    def key(r):
        return [(v["setting"], v["time_ns"]) for v in r["rows"]]

    result = []
    for r in records:
        if key(r) != key(base) or (r["anchor"], r["split"]) != (
            base["anchor"],
            base["split"],
        ):
            raise ValueError("Unmatched test readouts")
        by_block = np.array(r["block_mse"]) - base["block_mse"]
        result.append(
            {
                "law": r["law"],
                "k": r["k"],
                "heldout_rms": np.sqrt(np.mean(r["block_mse"])),
                "mse_difference": by_block.mean(),
                "paired_blocks": by_block.tolist(),
                "settings_improved": sum(
                    bool(np.mean(a["mse_by_block"]) < np.mean(b["mse_by_block"]))
                    for a, b in zip(r["rows"], base["rows"], strict=True)
                ),
            }
        )
    return sorted(result, key=lambda r: r["mse_difference"])


if __name__ == "__main__":
    split, cal = sys.argv[1:]
    packets, hashes = parents("swap-capacity")
    records = [f["swap-capacity.json"] for _, f in packets]
    if any((r["split"], r["calibration"]) != (split, cal) for r in records):
        raise ValueError("Wrong swap calibration")
    evidence(
        "swap-capacity-scores",
        {
            "split": split,
            "calibration": cal,
            "inputs": hashes,
            "ranking": score(records),
        },
    )
    verdict("diagnostic")
