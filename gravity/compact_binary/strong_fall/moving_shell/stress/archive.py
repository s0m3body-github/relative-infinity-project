"""Recover the two detector files for each published J0348 optical velocity."""

import argparse
import csv
import hashlib
import json
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen
from xml.etree import ElementTree

from simulator.comparison import rows

HERE = Path(__file__).parent
TAP = "https://archive.eso.org/tap_obs/sync"
RAW = "https://dataportal.eso.org/dataPortal/file/"
QUERY = (
    "SELECT dp_id, prog_id, object, dp_type, det_chip1id, mjd_obs, exposure, ra, dec, gris_path, slit_path "
    "FROM dbo.raw WHERE prog_id='088.D-0138(A)' AND dp_cat='SCIENCE' "
    "AND mjd_obs BETWEEN 55915 AND 55917 ORDER BY mjd_obs,dp_id"
)


def match(table, velocities):
    pairs = defaultdict(list)
    for r in table:
        if (
            r["gris_path"] == "GRIS_1200B"
            and r["slit_path"] == "LSLIT1_0ARCSEC"
            and abs(float(r["ra"]) - 57.1818) < 0.02
            and abs(float(r["dec"]) - 4.5366) < 0.02
        ):
            pairs[r["mjd_obs"]].append(r)
    matched = []
    for v in velocities:
        possible = []
        for start, frames in pairs.items():
            duration = float(frames[0]["exposure"])
            offset = (float(v["mjd"]) - float(start)) * 86400 - duration / 2
            # The direction has a positive barycentric light-time at this epoch.
            if 0 < offset < 600 and abs(float(v["exposure_s"]) - duration) < 0.025:
                possible.append((frames, offset))
        if len(possible) != 1:
            raise ValueError(f"Ambiguous match for exposure {v['id']}")
        frames, offset = possible[0]
        if {r["det_chip1id"] for r in frames} != {"Norma III", "Marlene"} or len(
            frames
        ) != 2:
            raise ValueError("Both detectors must occur once")
        for r in frames:
            matched.append(
                {
                    "exposure_id": v["id"],
                    "detector": r["det_chip1id"],
                    "dp_id": r["dp_id"],
                    "mjd_start_utc": r["mjd_obs"],
                    "duration_s": r["exposure"],
                    "published_mid_minus_utc_mid_s": f"{offset:.3f}",
                }
            )
    if len(set(r["dp_id"] for r in matched)) != len(matched):
        raise ValueError("One detector frame matched two velocity readings")
    return matched


def download(directory, item):
    dp = item["dp_id"]
    path = directory / (dp + ".fits.Z")
    if not path.exists():
        with urlopen(RAW + dp, timeout=60) as source:
            data = source.read()
        if data[:2] != b"\x1f\x9d":
            raise ValueError(f"Unexpected compressed file format for {dp}")
        temp = path.with_suffix(".part")
        temp.write_bytes(data)
        temp.replace(path)
    data = path.read_bytes()
    fits = subprocess.check_output(["uncompress", "-c", str(path)])
    if (
        not fits.startswith(b"SIMPLE  =")
        or len(fits) % 2880
        or dp[6:].encode() not in fits[:57600]
    ):
        raise ValueError(f"Invalid ESO FITS frame {dp}")
    return dict(item, bytes=len(data), sha256=hashlib.sha256(data).hexdigest())


def recover(out):
    directory = out / "raw"
    directory.mkdir(parents=True, exist_ok=True)
    table = out / "eso-frames.csv"
    if not table.exists():
        params = urlencode(
            {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": QUERY}
        )
        with urlopen(TAP + "?" + params, timeout=45) as src:
            table.write_bytes(src.read())
    matched = match(rows(table), rows(HERE / "velocities.csv"))
    with ThreadPoolExecutor(max_workers=4) as pool:
        result = list(pool.map(lambda r: download(directory, r), matched))
    with (out / "raw-frames.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=result[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(result)


def calibrations(out):
    directory = out / "associations"
    directory.mkdir(parents=True, exist_ok=True)
    frames = rows(out / "raw-frames.csv")

    def get(frame):
        dp = frame["dp_id"]
        path = directory / (dp + ".xml")
        if not path.exists():
            query = urlencode(
                {"dp_id": dp, "mode": "Raw2Raw", "responseformat": "votable"}
            )
            url = "https://archive.eso.org/calselector/v1/associations?" + query
            for attempt in range(3):
                try:
                    with urlopen(url, timeout=45) as source:
                        xml = source.read()
                    ElementTree.fromstring(xml)
                    path.write_bytes(xml)
                    break
                except (OSError, ElementTree.ParseError):
                    if attempt == 2:
                        raise
        tree = ElementTree.parse(path)
        fields = [f.get("name") for f in tree.findall(".//{*}FIELD")]
        entries = [
            dict(zip(fields, [(a.text or "").strip() for a in r], strict=True))
            for r in tree.findall(".//{*}TR")
        ]
        (main,) = [r for r in entries if r["semantics"] == "#this"]
        flags = main["description"]
        return (
            frame,
            'certified="true"' in flags and 'complete="true"' in flags,
            [
                (r["eso_category"], r["access_url"])
                for r in entries
                if r["semantics"] == "#calibration"
            ],
        )

    associated = defaultdict(list)
    incomplete = []
    with ThreadPoolExecutor(max_workers=4) as pool:
        for frame, complete, links in pool.map(get, frames):
            if not complete or not links:
                incomplete.append(frame["dp_id"])
            for key in links:
                associated[key].append(frame["dp_id"])
    with (out / "raw-calibrations.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("category", "access_url", "science_dp_ids"))
        writer.writerows(
            (category, url, " ".join(dps))
            for (category, url), dps in sorted(associated.items())
        )
    return {
        "science_frames": len(frames),
        "compressed_bytes": sum(int(f["bytes"]) for f in frames),
        "calibration_category_url_pairs": len(associated),
        "distinct_calibration_urls": len({u for _, u in associated}),
        "association_tables_without_complete_certification": incomplete,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/directional-stress"))
    parser.add_argument("--calibrations", action="store_true")
    args = parser.parse_args()
    recover(args.out)
    if args.calibrations:
        (args.out / "archive-summary.json").write_text(
            json.dumps(calibrations(args.out), indent=2) + "\n"
        )
