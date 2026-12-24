"""Retrieve the single-exposure UVES archive products of both QS Vir campaigns."""

import argparse
import csv
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from xml.etree import ElementTree

import requests

HERE = Path(__file__).resolve().parent


def products(parent):
    pid = parent["dp_id"]
    r = requests.get(
        "https://archive.eso.org/datalink/links",
        params={"ID": "ivo://eso.org/ID?" + pid},
        timeout=45,
    )
    r.raise_for_status()
    files = []
    for row in ElementTree.fromstring(r.content).findall(".//{*}TR"):
        t = [x.text for x in row]
        if (t[8] or "").startswith("UV_SSXP") or (
            parent["n_obs"] == "1" and t[4] == "#this"
        ):
            files.append(
                {
                    "parent": pid,
                    "id": t[1].rsplit("/", 1)[1],
                    "url": t[1],
                    "name": t[8],
                    "size": int(t[7]),
                    "arm": "blue" if "_BLU" in t[8] else "red",
                }
            )
    assert len(files) == int(parent["n_obs"]), (pid, len(files), parent["n_obs"])
    return files


def fetch(raw):
    raw.mkdir(exist_ok=True, parents=True)
    with (HERE / "inputs/parents.csv").open() as f:
        parents = list(csv.DictReader(f))
    with ThreadPoolExecutor(5) as pool:
        records = [row for group in pool.map(products, parents) for row in group]
    with (raw / "products.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=records[0])
        w.writeheader()
        w.writerows(records)

    def get(row):
        dest = raw / (row["id"] + ".fits")
        if dest.exists() and dest.stat().st_size == row["size"]:
            return
        for attempt in range(4):
            try:
                r = requests.get(row["url"], timeout=90)
                r.raise_for_status()
                if len(r.content) != row["size"] or not r.content.startswith(b"SIMPLE"):
                    raise ValueError(f"Incorrect file for {dest.name}")
                tmp = dest.with_suffix(".part")
                tmp.write_bytes(r.content)
                tmp.replace(dest)
                return
            except (requests.RequestException, ValueError):
                if attempt == 3:
                    raise
                time.sleep(attempt + 1)

    with ThreadPoolExecutor(10) as pool:
        for i, _ in enumerate(pool.map(get, records), 1):
            if i % 100 == 0:
                print(i, "/", len(records), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("raw", type=Path)
    fetch(p.parse_args().raw)
