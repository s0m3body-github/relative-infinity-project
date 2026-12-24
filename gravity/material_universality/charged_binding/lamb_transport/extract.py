"""Reproduce the archived phases, thesis cross-check, and daily JPL ranges."""

import argparse
import csv
import gzip
import re
import subprocess
from datetime import date, timedelta
from pathlib import Path
from urllib.request import Request, urlopen

from clocks.solar_potential.ephemeris import geometric_ranges
from ..rydberg_transport.extract import check

SOURCE = "https://dataverse.harvard.edu/api/access/datafile/{}?format=original"
PHASE_HASH = "ac04cec56dda53c323393bfd94bda31dcd05de27e1b27f4c719221d46a830ea1"
POWER_HASH = "89d3add80211391a9048cebc969c5e3a847918d6745b8669c88c9729e16ca867"
SPEED_HASH = "39cd3d82438b7d8c112803f943ffb0bf448b97141ab1919c1add109508c51196"
THESIS_HASH = "ac9635701f6acbf2ff89f3a2591c03621a54191772a5b87be2255c850082e9ce"
DATA = Path(__file__).with_name("data")


def thesis_table(source, out):
    check(source.read_bytes(), THESIS_HASH)
    content = subprocess.check_output(
        ["pdftotext", "-layout", str(source), "-"]
    ).decode()
    appendix = content.split("Table B.1: FOSOF lineshape parameters")[1]
    pattern = (
        r"^\s*([4-7])\s+(16\.27|22\.17|49\.86)\s+(\d+)\s+909\s+"
        r"(\d+\.\d+)\((\d+)\)\s+([\d.]+)\s+([\d. ]+)\((\d+)\)"
    )
    matches = re.findall(pattern, appendix, flags=re.MULTILINE)
    assert len(matches) == 116
    with (out / "thesis_b1.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            [
                "separation_cm",
                "voltage_kv",
                "field_v_cm",
                "offset_from_909mhz_khz",
                "se_khz",
                "reduced_chi2",
                "slope_mrad_per_khz",
                "slope_error_last_digits",
            ]
        )
        for d, v, e, f, se, chi, slope, slope_se in matches:
            writer.writerow(
                [d, v, e, f, int(se) / 10, chi, slope.replace(" ", ""), slope_se]
            )


def earth_sun(out):
    start, stop = date(2018, 3, 20), date(2018, 7, 9)
    days = [start + timedelta(days=i) for i in range((stop - start).days + 1)]
    mjds = [(d - date(1858, 11, 17)).days for d in days]
    ranges = []
    for i in range(0, len(mjds), 35):
        ranges.extend(geometric_ranges(mjds[i : i + 35]))
    with (out / "earth_sun.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["utc_date", "mjd", "range_au_at_0ut"])
        writer.writerows(zip(days, mjds, ranges, strict=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--phases", type=Path, help="Local copy of the original Dataverse CSV"
    )
    parser.add_argument(
        "--power", type=Path, help="Local copy of the original power calibration CSV"
    )
    parser.add_argument(
        "--speeds", type=Path, help="Local copy of the original beam-speed CSV"
    )
    parser.add_argument("--thesis", type=Path, help="Original York PDF for Table B.1")
    parser.add_argument(
        "--horizons", action="store_true", help="Fetch the JPL ephemeris"
    )
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    for name, path, datafile, digest in (
        ("fosof", args.phases, 3474929, PHASE_HASH),
        ("power", args.power, 3474932, POWER_HASH),
        ("beam_speed", args.speeds, 3474931, SPEED_HASH),
    ):
        if path:
            raw = path.read_bytes()
        else:
            request = Request(
                SOURCE.format(datafile),
                headers={
                    "User-Agent": "RelativeInfinityProject/1.0 (published data reproduction)"
                },
            )
            with urlopen(request, timeout=60) as response:
                raw = response.read()
        (args.out / (name + ".csv.gz")).write_bytes(
            gzip.compress(check(raw, digest), mtime=0)
        )
    if args.thesis:
        thesis_table(args.thesis, args.out)
    if args.horizons:
        earth_sun(args.out)


if __name__ == "__main__":
    main()
