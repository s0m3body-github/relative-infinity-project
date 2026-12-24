"""Fetch the geometric Earth–Sun ranges used in the PTB ratio test."""

import csv
from decimal import Decimal as D
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
# Nominal 2018 perihelion and aphelion epochs, to the nearest 0.00001 day.
APSIDES = {"58121.23264": "perihelion", "58305.69931": "aphelion"}


def geometric_ranges(times):
    """Return geometric Earth–Sun ranges in AU at the given ordered UTC MJDs."""
    query = dict(
        format="text",
        COMMAND="399",
        CENTER="500@10",
        OBJ_DATA="NO",
        EPHEM_TYPE="VECTORS",
        TIME_TYPE="UT",
        TLIST_TYPE="JD",
        TLIST=",".join("'" + str(D(t) + D("2400000.5")) + "'" for t in times),
        VEC_TABLE="3",
        CSV_FORMAT="YES",
        VEC_CORR="NONE",
        OUT_UNITS="AU-D",
    )
    url = "https://ssd.jpl.nasa.gov/api/horizons.api?" + urlencode(query)
    with urlopen(url, timeout=60) as response:
        result = response.read().decode()
    for required in ("Earth (399)", "Sun (10)", "AU-D", "$$SOE", "$$EOE"):
        if required not in result:
            raise ValueError(result[:2000])
    data = result.split("$$SOE")[1].split("$$EOE")[0].strip()
    ranges = []
    for time, row in zip(times, csv.reader(data.splitlines()), strict=True):
        assert D(row[0]) - D("2400000.5") == D(time)
        radius = D(row[9])
        assert D("0.98") < radius < D("1.02")
        ranges.append(str(radius))
    return ranges


def run():
    with (HERE / "ptb_ratio.csv").open() as stream:
        epochs = {row["mjd"]: "clock" for row in csv.DictReader(stream)}
    epochs.update(APSIDES)
    times = sorted(epochs, key=D)
    rows = [(t, epochs[t], radius) for t, radius in zip(times, geometric_ranges(times), strict=True)]
    with (HERE / "earth_sun.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["mjd", "role", "range_au"])
        writer.writerows(rows)


if __name__ == "__main__":
    run()
