"""Reduced Stokes quadratures and the independently archived reference curve."""

import argparse
import csv
import hashlib
import math
import zipfile
from bisect import bisect_right
from dataclasses import dataclass
from pathlib import Path

SOURCE = "https://zenodo.org/records/7858567"
ARCHIVE_MD5 = "af6b93e40c522f0c17f044f943860bbf"
HERE = Path(__file__).parent
PORTS = ("S11", "S12", "S21", "S22")
CONTROLS = (0, 90, 180, 270)


def split(angle):
    if angle == 360:
        return "repeat"
    return "calibration" if angle in CONTROLS else "test"


def sections(z, name):
    return [
        list(map(float, line.split()))
        for line in z.read(name).decode().splitlines()
        if line.strip() and not line.startswith("%")
    ]


def open_archive(path):
    with path.open("rb") as fp:
        digest = hashlib.file_digest(fp, "md5").hexdigest()
    if digest != ARCHIVE_MD5:
        raise ValueError("Use the dated Redchenko et al. Zenodo archive.")
    return zipfile.ZipFile(path)


def measured(z, port):
    (name,) = (
        n
        for n in z.namelist()
        if n.startswith("all_data/Fig 4/measurements/" + port + "_")
    )
    angles, freq, *records = sections(z, name)
    if len(angles) != 61 or len(freq) != 401 or len(records) != 2 * len(angles):
        raise ValueError("Unexpected Fig. 4 scan layout.")
    return angles, freq, records[: len(angles)], records[len(angles) :]


def theory(z, kind):
    folder = "all_data/Fig 4/theory/"

    def values(file):
        return [
            list(map(float, row.split(",")))
            for row in z.read(folder + file).decode().splitlines()
            if row.strip()
        ]

    (phase,) = values("221111_phase.txt")
    (freq,) = values("221111_omega.txt")
    matrix = values(kind + "_Omega1_20_Omega2_19.txt")
    if len(matrix) != len(freq) or any(len(row) != len(phase) for row in matrix):
        raise ValueError("The authors' calculation has an unexpected layout.")
    return phase, freq, matrix


def interpolate(x, y, value):
    i = max(0, min(len(x) - 2, bisect_right(x, value) - 1))
    f = min(1.0, max(0.0, (value - x[i]) / (x[i + 1] - x[i])))
    return y[i] * (1 - f) + y[i + 1] * f


def extract(archive, out):
    out.mkdir(parents=True, exist_ok=True)
    with (
        open_archive(archive) as z,
        (out / "phase_scan.csv").open("w", newline="") as fp,
    ):
        table = csv.writer(fp)
        table.writerow(
            [
                "port",
                "hardware_deg",
                "alpha_deg",
                "frequency_GHz",
                "I",
                "Q",
                "authors_Floquet_power",
                "split",
            ]
        )
        for port in PORTS:
            angles, freq, I, Q = measured(z, port)
            # The notebook's 6.127 GHz minus 2 MHz selects the nearest actual digitizer bin.
            i = min(range(len(freq)), key=lambda j: abs(freq[j] - 6.125))
            refl = port[1] == port[2]
            phase, omega, matrix = theory(z, "R" if refl else "T")
            native = matrix[omega.index(0.0)]
            for j, angle in enumerate(angles):
                alpha = int(angle) - 180
                p = math.radians(-alpha if port in ("S11", "S21") else alpha)
                table.writerow(
                    [
                        port,
                        int(angle),
                        alpha,
                        freq[i],
                        I[j][i],
                        Q[j][i],
                        interpolate(phase, native, p),
                        split(angle),
                    ]
                )


@dataclass(frozen=True)
class Reading:
    port: str
    angle: int
    alpha: int
    power: float
    reference: float
    split: str


def scan():
    with (HERE / "data/phase_scan.csv").open() as fp:
        return [
            Reading(
                r["port"],
                int(r["hardware_deg"]),
                int(r["alpha_deg"]),
                float(r["I"]) ** 2 + float(r["Q"]) ** 2,
                float(r["authors_Floquet_power"]),
                r["split"],
            )
            for r in csv.DictReader(fp)
        ]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    extract(args.archive, args.out)
