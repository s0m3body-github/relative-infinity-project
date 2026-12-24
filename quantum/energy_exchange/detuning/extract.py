"""Extract published swap durations and thresholded acquisition blocks from the archives."""

import argparse
import csv
import re
import subprocess
from hashlib import file_digest
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET

import h5py
import numpy as np

HASHES = {
    "2009supp.pdf": "4d8ffe5a9afd8a81f0620809fb0e9583fc56b99b4b8cb309412ac2e88afe0177",
    "rabi.h5": "75ce54662e21f66535b0da7e2179e8a6cdb519ed5b763e06194bb4ce3b44e78e",
    "scope.npz": "ed907a97a1a3a80a8ba359be479e4346e32e549b2fa52bf01b0378c38d9b2100",
}
NUM = re.compile(r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?")


def swap_times(pdf):
    with TemporaryDirectory() as tmp:
        svg = Path(tmp) / "s2.svg"
        subprocess.run(
            ["pdftocairo", "-f", "5", "-l", "5", "-svg", pdf, svg],
            check=True,
            stderr=subprocess.PIPE,
        )
        paths = ET.parse(svg).findall(".//{*}path")
    dots, xt, yt = [], [], []
    for p in paths:
        d = np.array(NUM.findall(p.get("d", "")), float)
        if p.get("fill") == "rgb(0%, 0%, 100%)":
            points = d.reshape(-1, 2)
            x, y = (points.max(0) + points.min(0)) / 2
            if 70 < y < 200:
                dots.append((x, y))
        elif p.get("stroke") == "rgb(0%, 0%, 0%)" and len(d) == 4:
            m = np.array(NUM.findall(p.get("transform", "")), float)
            if len(m) != 6:
                continue
            x = m[4] + m[0] * d[0]
            y = m[5] + m[3] * d[1]
            if abs(y - 207.67) < 0.05 and abs(d[2] - d[0]) < 0.01:
                xt.append(x)
            if abs(x - 351.30) < 0.05 and d[2] - d[0] < -19:
                yt.append(y)
    assert len(xt) == len(yt) == 6 and len(dots) == 15
    yt = sorted(yt, reverse=True)
    rows = []
    for n, (x, y) in enumerate(sorted(dots, reverse=True), 1):
        assert abs((x - min(xt)) / (max(xt) - min(xt)) - 1 / np.sqrt(n)) < 0.0001
        rows.append((n, round(25 * (yt[0] - y) / (yt[0] - yt[-1]), 4)))
    return rows


def extract(raw, out):
    out.mkdir(parents=True, exist_ok=True)
    for name, digest in HASHES.items():
        with (raw / name).open("rb") as f:
            assert file_digest(f, "sha256").hexdigest() == digest
    with (out / "swap_times.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["photons", "optimal_pulse_ns"])
        w.writerows(swap_times(raw / "2009supp.pdf"))
    with np.load(raw / "scope.npz", allow_pickle=False) as f:
        a = -f["data"] / 1e6
    np.savetxt(
        out / "scope_cut.csv",
        np.c_[np.arange(len(a)), a],
        delimiter=",",
        fmt=["%d", "%.7f"],
        header="interpolated_sample_ns,relative_probe_frequency_MHz",
        comments="",
    )
    with h5py.File(raw / "rabi.h5") as f:
        d = f["data"]
        setting = np.unique(d["x"][:])
        time = np.unique(d["internal sweep"][:])
        assert (len(setting), len(time)) == (73, 50)
        assert np.all(d["x"][:] == setting[:, None]) and np.all(
            d["internal sweep"][:] == time[None, :]
        )
        threshold = f["operations/readout_pulse"].attrs["threshold"]
        assert d["I"].shape == (3000, 3650)
        with (out / "swap_counts.csv").open("w", newline="") as stream:
            w = csv.writer(stream)
            w.writerow(
                ["setting", "duration_ns", *[f"block{i + 1}_of_200" for i in range(10)]]
            )
            counts = np.array(
                [
                    (d["I"][i : i + 200] < threshold).sum(0).reshape(73, 50)
                    for i in range(0, 2000, 200)
                ]
            )
            for j, s in enumerate(setting):
                for k, t in enumerate(time):
                    w.writerow([f"{s:.8f}", t, *counts[:, j, k]])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("raw", type=Path)
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    extract(a.raw, a.out)
