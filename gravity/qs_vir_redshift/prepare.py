"""Extract the line windows and observation metadata from ESO 1D spectra."""

import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers

HERE = Path(__file__).resolve().parent
WINDOWS = {
    "mg": (4469, 4493, 0.035),
    "na": (8166, 8214, 0.05),
    "sky": (6299, 6301.6, 0.035),
    "k": (7683, 7716, 0.05),
}
EPOCH = 48689.14228
PERIOD = 0.150757463


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def prepare(raw, output):
    output.mkdir(parents=True, exist_ok=True)
    with (raw / "products.csv").open() as f:
        products = sorted(csv.DictReader(f), key=lambda row: (row["arm"], row["name"]))
    arrays = {k: np.arange(*v) for k, v in WINDOWS.items()}
    spectra = {k: [] for k in WINDOWS}
    errors = {k: [] for k in WINDOWS}
    metadata = []
    for row in products:
        path = raw / (row["id"] + ".fits")
        with fits.open(path) as hdus:
            h = hdus[0].header
            assert h["SPECSYS"] == "TOPOCENT"
            keys = ["mg"] if row["arm"] == "blue" else ["na", "sky", "k"]
            data = hdus[1].data[0]
            index = len(spectra[keys[0]])
            wave = data["WAVE"]
            for key in keys:
                field = "BGFLUX_REDUCED" if key == "sky" else "FLUX_REDUCED"
                spectra[key].append(
                    np.interp(arrays[key], wave, data[field]).astype("f4")
                )
                errors[key].append(
                    np.interp(arrays[key], wave, data["ERR_REDUCED"]).astype("f4")
                )
            with path.open("rb") as binary:
                digest = hashlib.file_digest(binary, "sha256").hexdigest()
            metadata.append(
                dict(
                    **row,
                    sha256=digest,
                    raw=h["PROV1"],
                    index=index,
                    mjd=h["MJD-OBS"],
                    seconds=h["EXPTIME"],
                    bary=h["ESO QC VRAD BARYCOR"],
                    night=h["ESO OBS ID"],
                    year=h["DATE-OBS"][:4],
                    airmass=h["ESO TEL AIRM START"],
                )
            )
    iers.conf.auto_download = False
    site = EarthLocation.from_geodetic(-70.4045 * u.deg, -24.627 * u.deg, 2635 * u.m)
    star = SkyCoord("13h49m51.95s", "-13d13m37.5s")
    mid = Time(
        [r["mjd"] + r["seconds"] / 172800 for r in metadata],
        format="mjd",
        scale="utc",
        location=site,
    )
    bmjd = (mid.tdb + mid.light_travel_time(star)).mjd
    for row, day in zip(metadata, bmjd):
        row.update(bmjd=day, phase=((day - EPOCH) / PERIOD) % 1)
    write_csv(output / "exposures.csv", metadata)
    for key, vals in spectra.items():
        arrays[key + "_flux"] = np.array(vals)
        if key != "sky":
            arrays[key + "_err"] = np.array(errors[key])
    np.savez_compressed(output / "line_windows.npz", **arrays)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("raw", type=Path)
    p.add_argument("--out", type=Path, default=HERE / "inputs")
    args = p.parse_args()
    prepare(args.raw, args.out)
