"""Public GRAIL spacecraft vectors at six-minute epochs in the two published science windows."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import date, timedelta
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen
import time

PHASES = (
    ("PM", date(2012, 3, 1), date(2012, 5, 30)),
    ("XM", date(2012, 8, 30), date(2012, 12, 15)),
)
HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api"


def requests(folder):
    for phase, begin, end in PHASES:
        start = begin
        while start < end:
            stop = min(end, start + timedelta(days=20))
            for craft in (-177, -181):
                filename = f"{phase}_{start}_{craft}.txt"
                params = dict(
                    format="text",
                    COMMAND=f"'{craft}'",
                    CENTER="'500@301'",
                    EPHEM_TYPE="VECTORS",
                    START_TIME=f"'{start} 00:00'",
                    STOP_TIME=f"'{stop} 00:00'",
                    STEP_SIZE="'6 m'",
                    REF_PLANE="FRAME",
                    VEC_CORR="NONE",
                    CSV_FORMAT="YES",
                    VEC_TABLE="1",
                    OUT_UNITS="KM-S",
                )
                yield folder / filename, HORIZONS + "?" + urlencode(params)
            start = stop


def download(job):
    path, url = job
    if path.exists() and "$$EOE" in path.read_text():
        return
    for attempt in range(3):
        try:
            with urlopen(url, timeout=100) as f:
                s = f.read().decode()
            if "$$EOE" not in s:
                raise ValueError(s[-220:])
            path.write_text(s)
            return
        except (OSError, ValueError):
            if attempt == 2:
                raise
            time.sleep(2**attempt)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path)
    opt = p.parse_args()
    opt.out.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(download, requests(opt.out)))
