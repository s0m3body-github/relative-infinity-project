"""Recover the frequency sweeps and the independent Q3 preheat control from Wu et al."""

import argparse
import csv
import hashlib
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from ..extract import WORKBOOK_SHA256


def table(book, strings, number):
    sheet = ET.fromstring(book.read(f"xl/worksheets/sheet{number}.xml"))
    result = {}
    for row in sheet.findall(".//{*}row"):
        values = []
        for cell in row.findall("{*}c"):
            v = cell.findtext("{*}v")
            if v is not None:
                values.append(strings[int(v)] if cell.get("t") == "s" else v)
        result[int(row.get("r"))] = values
    return result


def extract(path, out):
    if hashlib.sha256(path.read_bytes()).hexdigest() != WORKBOOK_SHA256:
        raise ValueError("Expected the published Wu source workbook")
    with ZipFile(path) as book:
        strings = [
            "".join(el.itertext())
            for el in ET.fromstring(book.read("xl/sharedStrings.xml"))
        ]
        phase, heat = (table(book, strings, n) for n in (12, 13))
    assert phase[71] == [
        "Qubit",
        "Driving amplitude (a.u.)",
        "MW frequency (GHz)",
        "Phase shift (rad)",
    ]
    assert heat[7][0] == "Preheat time (µs)"
    out.mkdir(parents=True, exist_ok=True)
    with (out / "phase.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            ["sheet_row", "spin", "amplitude", "frequency_GHz", "phase_rad"]
        )
        for i in range(72, 1083):
            writer.writerow([i, *phase[i]])
    with (out / "preheat.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["time_us", "frequency_GHz", "probability"])
        for row in range(8, 13):
            for f, p in zip(heat[7][1:], heat[row][1:], strict=True):
                writer.writerow([heat[row][0], f, p])


def verify_hdf5(directory, extracted):
    """Check the Zenodo supplemental arrays against every workbook value in acquisition order."""
    import h5py
    import numpy as np

    with (extracted / "phase.csv").open() as stream:
        phase = list(csv.DictReader(stream))
    with h5py.File(directory / "fig_S6d.h5") as source:
        offset = 0
        for spin in ("Q3", "Q4"):
            group = source[spin]
            assert set(group) == {"amp", "freq", "phase shift"}
            for a, f, p in zip(
                group["amp"], group["freq"], group["phase shift"], strict=True
            ):
                track = phase[offset : offset + len(p)]
                assert all(row["spin"] == spin for row in track)
                np.testing.assert_allclose(
                    [float(r["amplitude"]) for r in track], a, rtol=0, atol=1e-14
                )
                np.testing.assert_allclose(
                    [float(r["frequency_GHz"]) for r in track],
                    f / 1000,
                    rtol=0,
                    atol=1e-13,
                )
                np.testing.assert_allclose(
                    [float(r["phase_rad"]) for r in track], p, rtol=0, atol=1e-15
                )
                offset += len(p)
        assert offset == len(phase) == 1011
    with (extracted / "preheat.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    with h5py.File(directory / "fig_S7.h5") as source:
        freq = source["freq"][:]
        assert np.all(np.diff(freq) < 0)
        n = 0
        for t, probs in zip(source["t_preheat"], source["prob"], strict=True):
            for f, prob in zip(freq, probs, strict=True):
                row = rows[n]
                assert [
                    float(row[k]) for k in ("time_us", "frequency_GHz", "probability")
                ] == [t, f / 1000, prob]
                n += 1
        assert n == len(rows) == 200


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--hdf5",
        type=Path,
        help="Verify against fig_S6d.h5 and fig_S7.h5 in this directory",
    )
    args = parser.parse_args()
    extract(args.workbook, args.out)
    if args.hdf5:
        verify_hdf5(args.hdf5, args.out)
