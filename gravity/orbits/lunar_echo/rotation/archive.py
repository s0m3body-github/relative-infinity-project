"""Recover Apache Point normal points from the public ILRS monthly files and POLAC."""

import argparse
import csv
import hashlib
import json
import re
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
from fractions import Fraction
from pathlib import Path
from statistics import median
from urllib.error import HTTPError
from urllib.request import urlopen

from .. import normal_points as n

HERE = Path(__file__).parent
TARGETS = ("apollo11", "luna17", "apollo14", "apollo15", "luna21")
EDC = "https://edc.dgfi.tum.de/pub/slr/data"
PARIS = "https://polac.obspm.fr/observations/OAPO0624.DAT"
LAST = "2024-01-19"
FIELDS = [
    "utc",
    "target",
    "roundtrip_s",
    "error_ps",
    "pressure_hpa",
    "temperature_c",
    "humidity_pct",
    "source",
]


def fetch(url, path):
    if path.exists():
        return path.read_bytes()
    for attempt in range(4):
        try:
            with urlopen(url, timeout=40) as response:
                data = response.read()
            break
        except HTTPError as exc:
            if exc.code == 404:
                return b""
            if attempt == 3:
                raise
        except OSError:
            if attempt == 3:
                raise
        time.sleep(2**attempt)
    if b"File or directory not found!" in data:
        return b""
    if not data or data.lstrip().startswith(b"<"):
        raise ValueError(f"Unexpected file format at {url}")
    path.write_bytes(data)
    return data


def crd(data, details=None, *, preserve_missing_error=False):
    for block in re.split(r"(?im)(?=^h1\s)", data.decode("ascii", errors="replace")):
        fields = {}
        records = []
        for line in block.splitlines():
            p = line.split()
            if p:
                fields[p[0].lower()] = p
                if p[0] == "11":
                    records.append(p)
        if "h2" not in fields or fields["h2"][2] != "7045":
            continue
        h4 = fields["h4"]
        t = datetime(*map(int, h4[2:8]))
        if h4[1] != "1" or abs(float(fields["c0"][2]) - 532) > 0.05:
            raise ValueError("Unexpected APOL measurement mode")
        target = TARGETS.index(fields["h3"][1].lower().strip())
        weather = fields["20"]
        for p in records:
            if p[4] != "2":
                raise ValueError("Normal point does not use station transmission epoch")
            secs = Fraction(p[1])
            instant = t.replace(hour=0, minute=0, second=0) + timedelta(
                seconds=int(secs)
            )
            if instant < t:
                instant += timedelta(days=1)
            frac = (secs - int(secs)) * 10**7
            if frac.denominator != 1:
                raise ValueError("Unexpected time-tag precision")
            utc = f"{instant.isoformat()}.{int(frac):07d}"
            quoted = re.search(
                r"normal point uncertainty of ([0-9.]+) \[ps\]", block, re.IGNORECASE
            )
            error = Fraction(quoted[1] if quoted else p[7])
            if int(fields["h1"][3]) >= 2025 and not quoted:
                if not preserve_missing_error:
                    raise ValueError(
                        f"Cannot use the raw shot RMS as the standard error for {utc}"
                    )
                error = None
            if details is not None:
                details[utc, target] = {
                    "start": t.isoformat(),
                    "end": datetime(*map(int, h4[8:14])).isoformat(),
                    "duration_s": float(p[5]),
                    "shots": int(p[6]),
                    "bin_rms_ps": float(p[7]),
                    "sigma_from_comment": bool(quoted),
                }
            point = n.Point(
                utc,
                target,
                Fraction(p[2]),
                error,
                float(weather[2]),
                float(weather[3]) - 273.15,
                int(float(weather[4])),
            )
            if not (
                400 < point.pressure_hpa < 1000
                and -50 < point.temperature_c < 55
                and 0 <= point.humidity_pct <= 100
            ):
                raise ValueError("Invalid weather for station record")
            rank = (int(h4[14]), *map(int, fields["h1"][3:7]), int(fields["h1"][2]))
            yield point, rank


def paris_rows(data):
    for line in data.decode("ascii").splitlines():
        if line[38:43] != "70610" or int(line[68:73]) != 5320:
            raise ValueError("Unexpected POLAC station or wavelength")
        utc = (
            datetime.strptime(line[2:16], "%Y%m%d%H%M%S").isoformat()
            + "."
            + line[16:23]
        )
        yield (
            n.Point(
                utc,
                int(line[37]),
                Fraction(int(line[23:37]), 10**13),
                Fraction(int(line[46:52]), 10),
                int(line[56:62]) / 100,
                int(line[62:66]) / 10,
                int(line[66:68]),
            ),
            line[80:].strip(),
        )


def overlap(first, second):
    keys = sorted(first.keys() & second.keys())
    delta = [float((first[k].time_s - second[k].time_s) * n.C / 2) for k in keys]
    return {
        "count": len(delta),
        "first_only": len(first) - len(keys),
        "second_only": len(second) - len(keys),
        "median_m": median(delta) if delta else None,
        "rms_m": (sum(x * x for x in delta) / len(delta)) ** 0.5 if delta else None,
        "max_abs_m": max(map(abs, delta)) if delta else None,
    }


def run(work, output, nasa):
    work.mkdir(parents=True, exist_ok=True)
    output.mkdir(parents=True, exist_ok=True)
    paris = fetch(PARIS, work / "OAPO0624.DAT")
    publications = {}
    versions = {}
    files = {}
    for p, label in paris_rows(paris):
        publications[p.utc, p.target] = p, label
    official = {}
    alternative = Counter()

    def one(spec):
        target, ym, folder, ext = spec
        file = f"{target}_{ym}.{ext}"
        url = f"{EDC}/{folder}/{target}/{ym[:4]}/{file}"
        data = fetch(url, work / file)
        return file, data, list(crd(data)) if data else []

    specs = [
        (t, f"{y}{m:02d}", d, e)
        for y in range(2019, 2025)
        for m in range(1, 13)
        if y < 2024 or m == 1
        for t in TARGETS
        for d, e in (("npt_crd", "npt"), ("npt_crd_v2", "np2"))
        if not (e == "np2" and y < 2022)
    ]
    with ThreadPoolExecutor(8) as pool:
        for name, data, items in pool.map(one, specs):
            if items:
                files[name] = hashlib.sha256(data).hexdigest()
            for p, rank in items:
                k = p.utc, p.target
                if k in official:
                    alternative["overlapping_CRD_rows"] += 1
                    if p.time_s != official[k].time_s:
                        alternative["changed_time"] += 1
                    if rank == versions[k] and p.time_s != official[k].time_s:
                        raise ValueError(
                            f"Conflicting station records at the same release {k}"
                        )
                if k not in official or rank > versions[k]:
                    official[k] = p
                    versions[k] = rank
    historic = {(p.utc, p.target): p for p in n.read()}
    oldpar = {k: p for k, (p, _) in publications.items() if k[0] < "2021"}
    later = lambda k: "2021" <= k[0] < LAST
    newpar = {k: p for k, (p, _) in publications.items() if later(k)}
    newedc = {k: p for k, p in official.items() if later(k)}
    meta = {
        "paris_url": PARIS,
        "paris_sha256": hashlib.sha256(paris).hexdigest(),
        "edc_root": EDC,
        "files": files,
        "historical_paris_minus_corrected_Zenodo": overlap(oldpar, historic),
        "later_edc_minus_paris": overlap(newedc, newpar),
        "duplicate_edc": dict(alternative),
        "historical_edc_minus_zenodo": overlap(
            {k: p for k, p in official.items() if k[0] < "2021"},
            {k: p for k, p in historic.items() if k[0] >= "2019"},
        ),
    }
    from .cddis import HOST

    nasa_values = {}
    nasa_versions = {}
    nasa_files = {}
    sessions = {}
    for path in sorted(nasa.glob("*.np2")):
        raw = path.read_bytes()
        count = 0
        session = {}
        for pt, rank in crd(raw, session):
            k = pt.utc, pt.target
            if k not in nasa_values or rank > nasa_versions[k]:
                nasa_values[k] = pt
                nasa_versions[k] = rank
                sessions[k] = session[k]
            elif rank == nasa_versions[k] and pt.time_s != nasa_values[k].time_s:
                raise ValueError(
                    f"NASA archive contains tied, conflicting releases at {k}"
                )
            count += 1
        if count:
            nasa_files[path.name] = hashlib.sha256(raw).hexdigest()
    if not nasa_values:
        raise ValueError(
            "Retrieve the NASA files before assembling the measurement set"
        )
    nasahist = {k: p for k, p in nasa_values.items() if k[0] < "2021"}
    nasanew = {k: p for k, p in nasa_values.items() if later(k)}
    meta.update(
        nasa_host=HOST,
        nasa_files=nasa_files,
        historical_nasa_minus_Zenodo=overlap(nasahist, historic),
        later_nasa_minus_edc=overlap(nasanew, newedc),
        later_nasa_minus_paris=overlap(nasanew, newpar),
        nasa_production_dates=dict(
            Counter("-".join(map(str, nasa_versions[k][1:4])) for k in nasanew)
        ),
    )
    merged = {**newpar, **newedc, **nasanew}
    for k in nasanew.keys() & newedc.keys():
        # A published later production supersedes an older archive copy.
        if versions[k][1:5] > nasa_versions[k][1:5] and newedc[k] != nasanew[k]:
            merged[k] = newedc[k]
    durations = {
        (p.utc, p.target): float(line[74:78])
        for line, (p, _) in zip(
            paris.decode().splitlines(), paris_rows(paris), strict=True
        )
    }
    rebinned = []
    for k in newpar.keys() - nasanew.keys() - newedc.keys():
        matches = [
            j
            for j in nasanew
            if j[1] == k[1]
            and sessions[j]["start"] <= k[0][:19] <= sessions[j]["end"]
            and durations[k] == sessions[j]["duration_s"]
        ]
        if len(matches) == 1:
            rebinned.append(
                {
                    "earlier_epoch": k[0],
                    "new_epoch": matches[0][0],
                    "reflector": k[1],
                    "duration_s": durations[k],
                }
            )
            merged.pop(k)
    meta["retimed_same_session"] = sorted(rebinned, key=lambda r: r["earlier_epoch"])
    meta["nasa_new_np_error_in_comment"] = sum(
        sessions[k]["sigma_from_comment"] for k in nasanew
    )
    with (output / "observations.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(FIELDS + ["shot_bin_rms_ps", "accepted_shots"])
        for k, p in sorted(merged.items()):
            if k in nasanew and p is nasanew[k]:
                label = "CDDIS-CRD2"
            elif k in newedc:
                label = "EDC-CRD" + str(versions[k][-1])
            else:
                label = "POLAC-" + publications[k][1]
            writer.writerow(
                [
                    p.utc,
                    p.target,
                    f"{float(p.time_s):.13f}",
                    float(p.error_ps),
                    p.pressure_hpa,
                    round(p.temperature_c, 3),
                    p.humidity_pct,
                    label,
                    sessions[k]["bin_rms_ps"] if k in sessions else "",
                    sessions[k]["shots"] if k in sessions else "",
                ]
            )
    meta["later_observations"] = len(merged)
    (output / "archives.json").write_text(json.dumps(meta, indent=2) + "\n")
    print({k: v for k, v in meta.items() if k not in ("files", "nasa_files")})


def observations(path=HERE / "data/observations.csv"):
    with path.open() as f:
        return [
            n.Point(
                r["utc"],
                int(r["target"]),
                Fraction(r["roundtrip_s"]),
                Fraction(r["error_ps"]),
                float(r["pressure_hpa"]),
                float(r["temperature_c"]),
                int(r["humidity_pct"]),
            )
            for r in csv.DictReader(f)
        ]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--work", type=Path, default=Path("build/lunar-rotation/monthly")
    )
    parser.add_argument("--out", type=Path, default=HERE / "data")
    parser.add_argument("--nasa", type=Path, default=Path("build/lunar-rotation/cddis"))
    a = parser.parse_args()
    run(a.work, a.out, a.nasa)
