"""Reconstruct the twelve Fig. 3 spectra from the Zenodo v2 HDF5 datasets."""

import argparse
import csv
import gzip
import hashlib
import io
import json
from itertools import groupby
from pathlib import Path

import h5py
import numpy as np

from ..temperature.extract import resonance

HERE = Path(__file__).parent
RUNS = {
    "amplitude": (
        1645807821593974076,
        1645809357310974076,
        1645810883347974076,
        1645812684962974076,
        1645814763508974076,
        1645816416373974076,
    ),
    "duration": (
        1646218124797974076,
        1646222711770974076,
        1646215182418974076,
        1646386521415974076,
        1646226034656974076,
        1646228690891974076,
    ),
}
PI_NS = (300, 290, 130, 280, 230, 310)

HEADER = [
    "spin",
    "protocol",
    "uuid",
    "amplitude_mV",
    "duration_us",
    "center_MHz",
    "se_MHz",
    "gaussian_MHz",
    "gaussian_se_MHz",
    "bins",
    "reduced_residual_rms",
]


def line_row(key, freq, prob, count):
    spin = key[0]
    fit = resonance(freq, prob, count, PI_NS[spin - 1])
    gauss = resonance(freq, prob, count, PI_NS[spin - 1], "gaussian")
    return (*key, fit[0], fit[1], gauss[0], gauss[1], fit[2], fit[3])


def refit(archive, out):
    out.mkdir(exist_ok=True, parents=True)
    with (
        gzip.open(archive, "rt") as src,
        (out / "centers.csv").open("w", newline="") as dest,
    ):
        writer = csv.writer(dest, lineterminator="\n")
        writer.writerow(HEADER)

        def key(r):
            return (
                int(r["spin"]),
                r["protocol"],
                int(r["uuid"]),
                float(r["amplitude_mV"]),
                float(r["duration_us"]),
            )

        for setting, bins in groupby(csv.DictReader(src), key):
            spectra = list(bins)
            arrays = [
                np.array([float(r[k]) for r in spectra])
                for k in ("frequency_Hz", "probability", "selected_shots")
            ]
            writer.writerow(line_row(setting, *arrays))


def run(source, out):
    out.mkdir(exist_ok=True, parents=True)
    metadata = {}
    with (
        (out / "centers.csv").open("w", newline="") as cf,
        gzip.GzipFile(filename=str(out / "spectra.csv.gz"), mode="wb", mtime=0) as gz,
        io.TextIOWrapper(gz, encoding="ascii", newline="") as raw,
    ):
        centers = csv.writer(cf, lineterminator="\n")
        centers.writerow(HEADER)
        bins = csv.writer(raw, lineterminator="\n")
        bins.writerow(
            [
                "spin",
                "protocol",
                "uuid",
                "amplitude_mV",
                "duration_us",
                "frequency_Hz",
                "probability",
                "selected_shots",
            ]
        )
        for protocol, runs in RUNS.items():
            for spin, uid in enumerate(runs, 1):
                file = source / f"ds_{uid}.hdf5"
                metadata[str(uid)] = {
                    "protocol": protocol,
                    "spin": spin,
                    "sha256": hashlib.sha256(file.read_bytes()).hexdigest(),
                }
                with h5py.File(file) as h:
                    assert int(h.attrs["uuid"]) == uid
                    amp = protocol == "amplitude"
                    axis = h["MW_Power" if amp else "Prepulse_Time"]
                    assert axis.attrs["units"] == ("mV" if amp else "ns")
                    freq = h["freq"][:]
                    for i, setting in enumerate(axis):
                        voltage, duration = (
                            (setting, 2.0) if amp else (200.0, setting / 1000)
                        )
                        key = (spin, protocol, uid, voltage, duration)
                        prob = h[f"read{spin}"][i]
                        count = h["total_selected"][i]
                        for x, y, n in zip(freq, prob, count, strict=True):
                            bins.writerow((*key, x, y, n))
                        if np.any(
                            (prob[np.isfinite(prob)] < 0)
                            | (prob[np.isfinite(prob)] > 1)
                        ):
                            raise ValueError(f"Unphysical probability {uid}/{i}")
                        centers.writerow(line_row(key, freq, prob, count))
    (out / "sources.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=Path("build/spin-temperature"))
    p.add_argument("--out", type=Path, default=HERE / "data")
    p.add_argument("--refit-bins", type=Path)
    a = p.parse_args()
    if a.refit_bins:
        refit(a.refit_bins, a.out)
    else:
        run(a.source, a.out)
