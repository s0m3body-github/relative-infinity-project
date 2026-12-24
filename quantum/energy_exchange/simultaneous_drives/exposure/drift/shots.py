"""Decode the deposited sensor voltages and accumulate consecutive repetition blocks."""

import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

from ..extract import RUNS

HERE = Path(__file__).parent
MATCH = {"amplitude": (10, 20), "duration": (6, 24)}


def cut_interval(volts, wanted_low, cells):
    """Intersection of threshold intervals from integer counts, excluding unavailable shots."""
    v = volts[cells].copy()
    v[~np.isfinite(v)] = np.inf
    v.sort(axis=-1)
    n = wanted_low[cells].astype(int).ravel()
    v = v.reshape(len(n), -1)
    idx = np.arange(len(n))
    low = v[idx, np.maximum(n - 1, 0)]
    high = v[idx, np.minimum(n, v.shape[1] - 1)]
    lower = np.max(low[(n > 0) & np.isfinite(low)])
    upper = np.min(high[(n < v.shape[1]) & np.isfinite(high)])
    if lower >= upper:
        raise ValueError(f"No common discriminator in [{lower},{upper}]")
    return [float(lower), float(upper)]


def extract(source, out):
    expected = json.loads((HERE.parent / "data/sources.json").read_text())
    out.mkdir(parents=True, exist_ok=True)
    metadata = {}
    blocks = {}
    for protocol, runs in RUNS.items():
        for q, uid in enumerate(runs, 1):
            path = source / f"ds_{uid}.hdf5"
            if (
                hashlib.sha256(path.read_bytes()).hexdigest()
                != expected[str(uid)]["sha256"]
            ):
                raise ValueError("Unexpected Zenodo file")
            with h5py.File(path) as h:
                total = h["total_selected"][:]
                published = h[f"read{q}"][:]
                has_count = np.isfinite(total)
                selected = np.where(has_count, total, 0).astype(int)
                control = has_count.copy()
                control[list(MATCH[protocol])] = False
                init = [h[k][:] for k in h if k.startswith("RAW_init")]
                pre = np.maximum.reduce(init)
                control &= np.all(np.isfinite(pre), axis=-1)
                bounds = {"initialization": cut_interval(pre, selected, control)}
                keep = pre <= np.mean(bounds["initialization"])
                bits = []
                for name in sorted(k for k in h if k.startswith("RAW_read")):
                    read = h[name][:]
                    prob = h[name[4:]][:]
                    successes = np.rint(np.nan_to_num(prob) * selected).astype(int)
                    windows = control & np.isfinite(prob)
                    # Selected low readings precede the high readings and masked entries.
                    stream = np.where(keep, read, np.inf)
                    bounds[name] = cut_interval(stream, selected - successes, windows)
                    bits.append(read > np.mean(bounds[name]))
                success = keep & np.logical_xor.reduce(bits)
                totals = keep.sum(axis=-1)
                wins = success.sum(axis=-1)
                actual = np.rint(np.nan_to_num(published) * selected).astype(int)
                diff_counts = np.abs(totals - selected)[has_count]
                diff_wins = np.abs(wins - actual)[np.isfinite(published)]
                key = f"q{q}_{protocol}"
                keep_blocks = (
                    keep[list(MATCH[protocol])].reshape(2, 50, 8, 250).sum(axis=-1)
                )
                success_blocks = (
                    success[list(MATCH[protocol])].reshape(2, 50, 8, 250).sum(axis=-1)
                )
                blocks[key + "_selected"] = keep_blocks.astype(np.uint16)
                blocks[key + "_flips"] = success_blocks.astype(np.uint16)
                blocks[key + "_freq"] = h["freq"][:]
                axis = h["MW_Power" if protocol == "amplitude" else "Prepulse_Time"][:]
                coordinates = axis[list(MATCH[protocol])]
                np.testing.assert_allclose(
                    coordinates,
                    [250, 500] if protocol == "amplitude" else [3125, 12500],
                )
                reps = h["repetition"][:]
                if not np.all(np.diff(reps) == 1):
                    raise ValueError("Nonconsecutive repetition axis")
                metadata[key] = {
                    "uuid": uid,
                    "threshold_intervals_mV": bounds,
                    "raw_shape": list(keep.shape),
                    "calibration_bins": int(control.sum()),
                    "compared_count_bins": int(has_count.sum()),
                    "compared_readout_bins": int(np.isfinite(published).sum()),
                    "selected_mismatched_bins": int(np.count_nonzero(diff_counts)),
                    "flip_mismatched_bins": int(np.count_nonzero(diff_wins)),
                    "max_count_error": int(diff_counts.max()),
                    "max_flip_error": int(diff_wins.max()),
                    "selected_per_setting": totals.sum(axis=1).tolist(),
                    "start": str(h.attrs["measurement_time"]),
                    "end": str(h.attrs["completed_time"]),
                }
                print(key, bounds, np.max(diff_counts), np.max(diff_wins), flush=True)
    np.savez_compressed(out / "shot_blocks.npz", **blocks)
    (out / "readouts.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=Path("build/spin-temperature"))
    p.add_argument("--out", type=Path, default=HERE / "data")
    a = p.parse_args()
    extract(a.source, a.out)
