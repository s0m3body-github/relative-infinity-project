"""Reduce the WMAP-only archive to the joint controls used by the sky forecasts."""

import argparse
import json
import tarfile
from pathlib import Path

import numpy as np

NAMES = ("H0", "omegam", "omegabh2", "ns002", "a002", "tau")


def reduce_archive(path):
    columns = {}
    with tarfile.open(path, "r|gz") as archive:
        for member in archive:
            if member.name in (*NAMES, "weight"):
                with archive.extractfile(member) as stream:
                    values = np.fromstring(
                        stream.read().decode("ascii"), sep=" "
                    ).reshape(-1, 2)
                if not np.array_equal(values[:, 0], np.arange(1, len(values) + 1)):
                    raise ValueError(f"Unmatched WMAP sample IDs in {member.name}.")
                columns[member.name] = values[:, 1].copy()
    weights = columns.pop("weight")
    values = np.column_stack([columns[name] for name in NAMES])
    return {
        "columns": NAMES,
        "rows": len(weights),
        "total_weight": float(weights.sum()),
        "mean": np.average(values, axis=0, weights=weights).tolist(),
        "covariance": np.cov(values.T, aweights=weights, ddof=0).tolist(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(reduce_archive(args.archive), indent=2) + "\n")
