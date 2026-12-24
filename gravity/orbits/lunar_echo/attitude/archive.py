"""Read station metadata and, after prediction, the two 2026 CRD measurement streams."""

import argparse
import csv
import hashlib
import json
import re
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
from decimal import Decimal
from pathlib import Path

from ..rotation.archive import TARGETS
from ..rotation.cddis import HOST, retrieve

WORK = Path("build/lunar-attitude")
META = (
    "station",
    "utc",
    "target",
    "wavelength_nm",
    "pressure_hpa",
    "temperature_c",
    "humidity_pct",
)
OBS = ("roundtrip_s", "error_ps", "shot_rms_ps", "shots")
WAVES = {"7045": 532.0, "7845": 1064.2}


def utc_at(start, end, seconds):
    sec = Decimal(seconds)
    t = start.replace(hour=0, minute=0, second=0) + timedelta(seconds=int(sec))
    t = min(
        (t, t + timedelta(days=1), t - timedelta(days=1)),
        key=lambda x: max((start - x).total_seconds(), (x - end).total_seconds(), 0.0),
    )
    return t.isoformat() + format(sec - int(sec), ".12f")[1:]


def weather_at(epoch, samples):
    t = datetime.fromisoformat(epoch)
    times = [datetime.fromisoformat(row[0]) for row in samples]
    if t <= times[0]:
        return samples[0][1:]
    for i in range(1, len(times)):
        if t <= times[i]:
            w = (t - times[i - 1]) / (times[i] - times[i - 1])
            return tuple(
                (1 - w) * a + w * b for a, b in zip(samples[i - 1][1:], samples[i][1:])
            )
    return samples[-1][1:]


def run(folder, out, observations=False, download=False):
    if observations and not (out / "freeze.json").is_file():
        raise ValueError("A forecast digest is required before extracting observations")
    if download:
        folder.mkdir(parents=True, exist_ok=True)
        with ThreadPoolExecutor(5) as pool:
            list(pool.map(retrieve, [(t, 2026, folder) for t in TARGETS]))
    out.mkdir(parents=True, exist_ok=True)
    records, hashes = {}, {}
    for file in sorted(folder.glob("*_2026??.np2")):
        if not 1 <= int(file.stem[-2:]) <= 10:
            continue
        data = file.read_bytes()
        hashes[file.name] = hashlib.sha256(data).hexdigest()
        for block in re.split(r"(?im)(?=^h1\s)", data.decode("ascii")):
            lines = [l.split() for l in block.splitlines() if l.strip()]
            fields = {v[0].lower(): v for v in lines}
            if "h2" not in fields:
                continue
            station = fields["h2"][2]
            wave = float(fields["c0"][2])
            if station not in WAVES or abs(wave - WAVES[station]) > 0.01:
                continue
            h4 = fields["h4"]
            if h4[1] != "1" or h4[15:22] != ["0", "0", "0", "1", "0", "2", "0"]:
                raise ValueError(f"Unmodelled station correction {h4}")
            rank = (int(h4[14]), *map(int, fields["h1"][3:7]))
            start = datetime(*map(int, h4[2:8]))
            end = datetime(*map(int, h4[8:14]))
            target = TARGETS.index(fields["h3"][1].lower())
            weather = sorted(
                (
                    utc_at(start, end, v[1]),
                    float(v[2]),
                    float(v[3]) - 273.15,
                    float(v[4]),
                )
                for v in lines
                if v[0] == "20"
            )
            if not weather:
                raise ValueError("Missing surface meteorology")
            for v in lines:
                if v[0] != "11":
                    continue
                if v[4] != "2":
                    raise ValueError("Expected station transmit event")
                utc = utc_at(start, end, v[1])
                if not "2026-01" <= utc[:7] <= "2026-10":
                    continue
                row = (station, utc, target, wave, *weather_at(utc, weather))
                if observations:
                    e = (
                        re.search(
                            r"normal point uncertainty of ([0-9.]+) \[ps\]",
                            block,
                            re.IGNORECASE,
                        )
                        if station == "7045"
                        else None
                    )
                    row += (v[2], e[1] if e else "", v[7], int(v[6]))
                key = (station, utc, target)
                if key in records:
                    previous, other = records[key]
                    if previous == rank and row != other:
                        raise ValueError("Ambiguous duplicate observation")
                    if previous >= rank:
                        continue
                records[key] = rank, row
    if not records:
        raise ValueError("No matching records")
    name = "observations.csv" if observations else "epochs.csv"
    with (out / name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow((*META, *(OBS if observations else ())))
        writer.writerows(records[k][1] for k in sorted(records))
    if not observations:
        (out / "archive.json").write_text(
            json.dumps(
                {
                    "host": HOST,
                    "directory": "/pub/slr/data/npt_crd_v2/{target}/2026",
                    "sha256": hashes,
                },
                indent=2,
            )
            + "\n"
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=WORK / "cddis")
    p.add_argument("--out", type=Path, default=WORK)
    p.add_argument("--download", action="store_true")
    p.add_argument("--observations", action="store_true")
    a = p.parse_args()
    run(a.folder, a.out, a.observations, a.download)
