"""Recover calibrated turntable records and solar projections from the Eöt-Wash archive."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen

import numpy as np
from scipy.io import loadmat
from scipy.spatial import cKDTree
from astropy.coordinates import get_sun
from astropy.time import Time
import astropy.units as units

REV = "1e103b78b5c3f2d948a30da4f1e7301c6b6f83f5"
REPO = "EotWash/EP-Analysis-Sun"
RUNS = (
    6891,
    6893,
    6895,
    6896,
    6897,
    6900,
    6903,
    6904,
    6905,
    6923,
    6925,
    6926,
    6927,
    6930,
    6931,
    6936,
    6939,
    6949,
    6950,
    6954,
    6955,
    6956,
    6958,
    6962,
    6964,
)
DAY = 86400


def source(cache, name, tree):
    target = cache / name

    def valid():
        if not target.exists() or target.stat().st_size != tree[name]["size"]:
            return False
        h = hashlib.sha1(f"blob {target.stat().st_size}\0".encode())
        with target.open("rb") as f:
            for block in iter(lambda: f.read(1024**2), b""):
                h.update(block)
        return h.hexdigest() == tree[name]["sha"]

    if not valid():
        target.parent.mkdir(parents=True, exist_ok=True)
        url = f"https://raw.githubusercontent.com/{REPO}/{REV}/" + quote(name)
        from shutil import copyfileobj

        with urlopen(url, timeout=90) as resp, target.open("wb") as out:
            copyfileobj(resp, out)
        if not valid():
            raise ValueError(f"Archive content differs: {name}")
    return target


def run(cache, out):
    with urlopen(
        f"https://api.github.com/repos/{REPO}/git/trees/{REV}?recursive=1", timeout=30
    ) as f:
        tree = {r["path"]: r for r in json.load(f)["tree"]}
    # Same noise normalization as NewWashMultiRunSun.m, before the percentile cut.
    kappa = 3.78e-5 * (2 * np.pi * 6.8567e-4) ** 2
    thermal = np.sqrt(4 * 1.38064852e-23 * 293 * kappa / 1.13e5)
    data = []
    for i, number in enumerate(RUNS, 1):
        v = loadmat(source(cache, f"Fits/run{number}Fits.mat", tree))["out"]
        day = (v[0] % 31556926 + (31556926 if i >= 10 else 0)) / DAY
        polarity = 1 if i < 3 or 13 < i < 20 else -1
        for d, c, s, u in zip(day, *v[1:4]):
            data.append((number, d, c, s, u / thermal, polarity))
    a = np.array(data)
    raw = np.loadtxt(source(cache, "Basis Functions/sunVectMin.out", tree))
    # Retain the original one-minute spatial basis. Match the archive's four
    # clock adjustments directly, without filtering timestamps as a signal.
    t = raw[:, 0]
    times = (
        t
        - ((t > 307.042).astype(float) + (t < 69.082) + (t < 433.041) + (t > 671.041))
        / 24
    )
    near = cKDTree(times[:, None]).query(a[:, 1, None])[1]
    # Only the distance uses approximate civil dates. Daily solar pointing is
    # read directly from the experimental basis at the adjusted time above.
    radius = get_sun(
        Time(60310 + a[:, 1], format="mjd", scale="utc")
    ).distance.to_value(units.au)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "run day torque_cos_Nm torque_sin_Nm misfit_over_thermal polarity basis_1 basis_2 distance_au".split()
        )
        for row, (n, e), r in zip(data, raw[near, 1:3], radius):
            writer.writerow([*row, n, e, r])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    run(args.cache, args.output)
