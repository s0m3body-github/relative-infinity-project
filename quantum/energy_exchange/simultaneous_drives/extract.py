"""Extract Wu et al. Fig. 4d with the original phase values and fit uncertainties."""

import argparse
import csv
import hashlib
from decimal import Decimal
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

WORKBOOK_SHA256 = "c3ab5a3cd1013c1de39b901cb0ef369816536162345099b6e3e9f0cdce76fc50"


def extract(workbook, output):
    if hashlib.sha256(workbook.read_bytes()).hexdigest() != WORKBOOK_SHA256:
        raise ValueError("Expected the publisher's source workbook for Wu et al.")
    with ZipFile(workbook) as source:
        strings = [
            "".join(el.itertext())
            for el in ET.fromstring(source.read("xl/sharedStrings.xml"))
        ]
        sheet = ET.fromstring(source.read("xl/worksheets/sheet5.xml"))
    data = {}
    for cell in sheet.findall(".//{*}c"):
        value = cell.findtext("{*}v")
        data[cell.get("r")] = strings[int(value)] if cell.get("t") == "s" else value
    if (
        data["A1"] != "Fig4"
        or data["A3"] != "Panel d: Amplitude dependence of crosstalk phase"
    ):
        raise ValueError("Expected the Fig4 phase calibration sheet")
    drives = {"Drive Q2": "Q2", "Drive Q4": "Q4", "Drive Q2 and Q4": "both"}
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            ["sheet_row", "drives", "amplitude", "phase_rad", "fit_error_rad"]
        )
        for i in range(5, 30):
            # Recover the programmed decimal settings shared between the three scans.
            amplitude = (
                Decimal(data[f"B{i}"]).quantize(Decimal("0.000000000001")).normalize()
            )
            writer.writerow(
                [
                    i,
                    drives[data[f"A{i}"]],
                    format(amplitude, "f"),
                    data[f"C{i}"],
                    data[f"D{i}"],
                ]
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    extract(args.workbook, args.output)
