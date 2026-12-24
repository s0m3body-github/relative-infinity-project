"""Extract the authors' printed segment estimators and errors from Tables 6, 7, 10 and 11."""

import argparse
import csv
import re
from pathlib import Path
from subprocess import check_output


def extract(pdf, path):
    lines = check_output(
        ["pdftotext", "-layout", str(pdf), "-"], text=True
    ).splitlines()
    num = r"(-?\d+\.\d+)"
    segment = r"^\s*(\d+(?:-\d+)?)(∗?)\s+"
    solutions = re.compile(
        segment + (num + r"\s*±\s*" + num + r"\s+") * 4 + num + r"\s+" + num + r"\s*$"
    )
    errors = re.compile(segment + (num + r"\s+") * 3 + num + r"\s*$")
    records = {}
    sys_rows = {}
    instrument = None
    kind = None
    for line in lines:
        label = re.match(r"\s*Table (\d+)\. ", line)
        if label:
            table = int(label[1])
            instrument = {6: "SUREF", 7: "SUEP", 10: "SUREF", 11: "SUEP"}.get(table)
            kind = "centre" if table in (6, 7) else "errors"
        if instrument is None:
            continue
        row = (solutions if kind == "centre" else errors).match(line)
        if row is None:
            continue
        key = (instrument, row[1])
        fields = row.groups()[2:]
        if kind == "centre":
            if key in records:
                raise ValueError("Duplicate printed solution")
            records[key] = ["V3" if row[2] else "V2", *fields[:8]]
        else:
            if key in sys_rows:
                raise ValueError("Duplicate systematic table row")
            sys_rows[key] = fields
    if len(records) != 32 or records.keys() != sys_rows.keys():
        raise ValueError("Unexpected table coverage")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "instrument",
                "segment",
                "mode",
                "x_mecm",
                "se_x_mecm",
                "x_adam",
                "se_x_adam",
                "z_mecm",
                "se_z_mecm",
                "z_adam",
                "se_z_adam",
                "thermal",
                "quadratic",
                "systematic",
                "table_noise",
            ]
        )
        for key, row in records.items():
            w.writerow([*key, *row, *sys_rows[key]])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    extract(a.pdf, a.out)
