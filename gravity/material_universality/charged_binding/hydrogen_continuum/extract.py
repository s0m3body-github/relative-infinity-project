"""Recover the wavelength samples from the authors' archived files. Requires Astropy for FITS."""

import argparse
import csv
import hashlib
import io
import zipfile
from pathlib import Path

from astropy.io import fits


def archive(path):
    raw = path.read_bytes()
    # MEDOC's delivered stream has a leading LF and lacks the terminal zero
    # of the empty-comment length. Accept that precisely identified wrapper.
    if raw.startswith(b"\nPK\x03\x04") and raw[-21:-17] == b"PK\x05\x06":
        raw = raw[1:] + b"\x00"
    z = zipfile.ZipFile(io.BytesIO(raw))
    if z.testzip() is not None:
        raise ValueError(f"Bad member CRC in {path}")
    return z


def recover(source, out):
    out.mkdir(parents=True, exist_ok=True)
    with (out / "spectra.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["profile", "wavelength_A", "radiance_native"])

        def write(profile, pairs):
            for x, y in pairs:
                if 905 <= float(x) <= 940:
                    writer.writerow([profile, x, y])

        with archive(source / "curdt.zip") as z:
            payload = z.read("Supplementary/sumer_disc_spectra.fits")
            if (
                hashlib.sha256(payload).hexdigest()
                != "81f7236352ae5aa47d4cdd48f2ab60de0ceadbcb8f3bc01503035279f656b2e6"
            ):
                raise ValueError("Unexpected SUMER FITS edition.")
            with fits.open(io.BytesIO(payload)) as hdus:
                for name in ("QUIETSUN", "SUNSPOT", "CORONALHOLE"):
                    table = hdus["SUMER_" + name].data
                    write(
                        "curdt_" + name.lower(),
                        (
                            (format(float(x), ".12g"), format(float(y), ".12g"))
                            for x, y in zip(table["WAVEL"], table["INTEN"], strict=True)
                        ),
                    )

        with archive(source / "medoc.zip") as z:
            for label in ("QS", "A1", "A2"):
                filename = "PRM99_" + label + "_cal.txt"
                write(
                    "parenti_" + label.lower(),
                    (
                        line.split()
                        for line in z.read(filename).decode().splitlines()
                        if line.strip()
                    ),
                )

        with archive(source / "qs-windows.zip") as z:
            for limits in ("890.99_912.22", "903.65_924.92", "916.58_937.83", "929.04_950.36"):
                name = "QS_" + limits + "_cal.txt"
                write(
                    "window_" + limits.split("_")[0],
                    (line.split() for line in z.read(name).decode().splitlines() if line.strip()),
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    recover(args.source_dir, args.out)
