"""Recover the matched Fig. 4 groups and geometric Earth–Sun ranges from the original sources."""

import argparse
import csv
import io
from collections import defaultdict
from datetime import date, timedelta
from decimal import Decimal
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree
from zipfile import ZipFile

from clocks.solar_potential.ephemeris import geometric_ranges

DATA = Path(__file__).with_name("data")
GROUPS = ("G1A", "G1B", "G1C", "G7A", "G7B")


def rows(name):
    with (DATA / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def campaign_dates(row):
    first, last = (date.fromisoformat(row[k]) for k in ("start", "end"))
    exclude = {int(day) for day in row["exclude_days"].split()}
    days = (first + timedelta(days=k) for k in range((last - first).days + 1))
    return [day for day in days if day.day not in exclude]


def dates():
    wanted = {d for r in rows("campaigns.csv") for d in campaign_dates(r)}
    wanted.update(date.fromisoformat(r["date"]) for r in rows("cycles.csv"))
    return sorted(wanted)


def write_csv(path, header, records):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def ephemeris(out):
    days = dates()
    result = []
    for i in range(0, len(days), 24):
        part = days[i : i + 24]
        mjds = [Decimal((d - date(1858, 11, 17)).days) + Decimal(".5") for d in part]
        result.extend(zip(part, mjds, geometric_ranges(mjds), strict=True))
    write_csv(out / "earth_sun.csv", ["utc_date", "mjd_noon", "range_au"], result)


def figure4(path, out):
    xml = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with ZipFile(path) as book:
        strings = [
            "".join(node.itertext())
            for node in ElementTree.fromstring(book.read("xl/sharedStrings.xml"))
        ]
        result = []
        for sheet in (1, 3):
            root = ElementTree.fromstring(book.read(f"xl/worksheets/sheet{sheet}.xml"))
            for line in root.find(xml + "sheetData"):
                values = []
                for cell in line:
                    value = cell.findtext(xml + "v")
                    values.append(
                        strings[int(value)] if cell.get("t") == "s" else value
                    )
                if values and values[0] in GROUPS:
                    result.append([values[i] for i in (0, 2, 3, 4)])
    if tuple(r[0] for r in result) != GROUPS:
        raise ValueError("Unexpected Fig. 4 group labels")
    write_csv(
        out / "figure4.csv",
        ["group", "published_hz", "total_se_hz", "without_corrections_hz"],
        result,
    )


def preparation(path, out):
    result = []
    with ZipFile(path) as archive:

        def metadata(group, key):
            name = f"{group}/Metadata/{group}_{key}.csv"
            with archive.open(name) as stream:
                return list(
                    csv.DictReader(io.TextIOWrapper(stream, encoding="utf-8-sig"))
                )

        for g in GROUPS:
            detunings = defaultdict(list)
            accepted = {
                r["ScanUID"]
                for r in metadata(g, "scans_valid_main_analysis_mask")
                if r["Value"] == "True"
            }
            for scan in metadata(g, "scans"):
                if scan["ScanUID"] in accepted:
                    detunings[scan["dfScans_ExpParams_FCUID"]].append(
                        float(scan["dfCombFreqs_1S2SF0_Freq"])
                    )
            for cycle in metadata(g, "fcs"):
                key = cycle["FCUID"]
                if key in detunings:
                    result.append(
                        (
                            g,
                            key,
                            cycle["FC1S2SLaserPowerMean"],
                            mean(detunings[key]),
                            cycle["DayNozzleTemp"],
                        )
                    )
    write_csv(
        out / "preparation.csv",
        ["group", "cycle", "power_w", "detuning_hz", "nozzle_k"],
        result,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--figure4", type=Path)
    parser.add_argument("--preparation", type=Path)
    parser.add_argument("--ephemeris", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.preparation:
        preparation(args.preparation, args.out)
    if args.figure4:
        figure4(args.figure4, args.out)
    if args.ephemeris:
        ephemeris(args.out)
