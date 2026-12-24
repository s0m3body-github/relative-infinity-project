"""Reduce the pinned Fig. 3c HDF5 readouts to calibrated-input counts."""

import itertools
import sys
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
W_CAL = ["160440", "165511", "175556", "190334", "202234", "222038", "232647", "003032"]
W_MAP = ["161939", "171210", "181404", "193655", "203858", "223536", "235515", "004541"]


def counts(file, threshold, blocks):
    """Six consecutive classifications at each displacement, in acquisition order."""
    signal = file["data/I"]
    grid = (39, 39, 3, 2)
    per_rep = int(np.prod(grid))
    reps, rem = divmod(signal.size, per_rep)
    assert rem == 0 and reps == int(file.attrs["reps"])
    edges = np.linspace(0, reps, blocks + 1, dtype=int)
    result = np.zeros((blocks, *grid), dtype=np.uint32)
    row_size = int(np.prod(signal.shape[1:]))
    assert per_rep % row_size == 0
    rows = per_rep // row_size
    for b, (start, stop) in enumerate(itertools.pairwise(edges)):
        for i in range(start, stop, 32):
            read = signal[i * rows : min(i + 32, stop) * rows]
            classified = (read < threshold).reshape(-1, *grid)
            result[b] += classified.sum(axis=0, dtype=np.uint32)
    return result, np.diff(edges)


def extract(raw):
    curves, axes, w_counts, reps = [], [], [], []
    for cal, run in zip(W_CAL, W_MAP, strict=True):
        with h5py.File(raw / f"{cal}_somerset_wigner_1d.h5") as f:
            curves.append(f["data/state"][:])
            axes.append(f["data/x"][:, 0])
        with h5py.File(raw / f"{run}_somerset_wigner_2d.h5") as f:
            c, r = counts(f, -0.00014472961900504353, 1)
            w_counts.append(c[0])
            reps.append(r[0])
    with h5py.File(raw / "172001_somerset_characteristic_function_1D.h5") as f:
        c_cal = f["data/state"][:]
    with h5py.File(raw / "173008_somerset_characteristic_function_1D.h5") as f:
        contrast = f["data/state"][:]
    with h5py.File(raw / "174656_somerset_characteristic_function_2D.h5") as f:
        c_counts, c_reps = counts(f, -0.0002898168253436553, 10)
    assert len(set(c_reps)) == 1
    np.savez_compressed(
        HERE / "data/fig3c_counts.npz",
        w_x=axes,
        w_cal=curves,
        w_count=w_counts,
        w_reps=reps,
        c_cal=c_cal,
        c_contrast=contrast,
        c_count=c_counts,
        c_reps=c_reps,
    )
    print("Repetitions per Wigner run and characteristic block:", reps, c_reps)


if __name__ == "__main__":
    extract(Path(sys.argv[1]))
