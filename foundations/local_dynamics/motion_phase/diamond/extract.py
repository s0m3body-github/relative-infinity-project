"""Extract scan totals from the pinned Hincks, Granade and Cory release."""

import argparse
import io
import re
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.io import loadmat

COMMIT = "cc1dc7c7bb1f05b1e04558ea8993567652160c35"
HERE = Path(__file__).resolve().parent


def extract(archive, output):
    arrays = {}
    with ZipFile(archive) as source:
        if source.comment.decode() != COMMIT:
            raise ValueError("Unexpected source revision")
        for mode, times, count in [("rabi", 100, 483), ("ramsey", 200, 400)]:
            pattern = rf"/data/rabi-ramsey-data1/{mode}_data/Avg(\d+).mat$"
            records = sorted(
                (int(m[1]), path)
                for path in source.namelist()
                if (m := re.search(pattern, path))
            )
            ids = [idx for idx, path in records]
            expected = (
                set(range(1, count + 1))
                if mode == "ramsey"
                else set(range(1, 486)) - {369, 398}
            )
            if set(ids) != expected or len(ids) != count:
                raise ValueError(f"Unexpected {mode} scan IDs")
            values = np.stack(
                [loadmat(io.BytesIO(source.read(path)))["M"] for _, path in records]
            )
            if values.shape != (count, times, 3) or values.dtype.kind != "u":
                raise ValueError(f"Unexpected {mode} counts")
            arrays[mode] = values
            arrays[mode + "_id"] = np.array(ids)
    np.savez_compressed(output, **arrays)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--out", type=Path, default=HERE / "counts.npz")
    args = parser.parse_args()
    extract(args.archive, args.out)
