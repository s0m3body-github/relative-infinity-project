"""Reproduce the two Keck programmes from their public, checksum-pinned FITS files."""

import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import sleep
from urllib.parse import urlencode
from urllib.request import urlopen


HERE = Path(__file__).parent
SERVICE = "https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?"


def files():
    with (HERE / "data/keck-files.csv").open() as stream:
        return list(csv.DictReader(stream))


def fetch(row, raw):
    name = row["koaid"]
    path = raw / name
    expected = row["sha256"]
    if path.exists():
        if sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Existing file failed checksum: {path}")
        return
    url = SERVICE + urlencode({"return_mode": "json", "filehand": row["filehand"]})
    for attempt in range(3):
        try:
            with urlopen(url, timeout=90) as network:
                content = network.read()
            if (
                len(content) != int(row["bytes"])
                or sha256(content).hexdigest() != expected
            ):
                raise ValueError(f"Archive response failed checksum: {name}")
            with NamedTemporaryFile(dir=raw, delete=False) as temp:
                temp.write(content)
            Path(temp.name).replace(path)
            return
        except OSError:
            if attempt == 2:
                raise
            sleep(2**attempt)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    raw = a.out / "raw"
    raw.mkdir(exist_ok=True, parents=True)
    rows = files()
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(lambda row: fetch(row, raw), rows))
    print(f"Verified {len(rows)} public FITS files")
