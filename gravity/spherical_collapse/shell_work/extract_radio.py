"""Reproduce the VLBA tables and session-mean geometry from the paper, schedules and DE430."""

import argparse
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
import re

import numpy as np
from astropy.time import Time
from jplephem.spk import SPK

from gravity.qs_vir_redshift.prediction import C, GM
from .extract import write

BANDS = ("43GHz", "23GHz", "15GHz")
MODES = {"v7mm": BANDS[0], "v1cm": BANDS[1], "v2cm": BANDS[2]}
PAIR = re.compile(r"([-+]?\d+\.\d+)\s*±\s*(\d+\.\d+)")
MAS = np.degrees(1) * 3600 * 1000
BASE = "https://www.vlba.nrao.edu/astro/VOBS/astronomy/oct05/"


def paper_tables(paper, out):
    content = paper.read_text().replace("−", "-")
    start = content.rindex("Table 1. Apriori")
    tables = content[start:]
    names = {}
    for m in re.finditer(
        r"^(3C279|J\d+-\d+)\s+(\d+) (\d+) ([\d.]+)±\s*[\d.]+\s+([-+]\d+) (\d+) ([\d.]+)±",
        tables,
        re.M,
    ):
        name, h, minute, s, d, arc, sec = m.groups()
        ra = 15 * (int(h) + int(minute) / 60 + float(s) / 3600)
        dec = np.sign(int(d)) * (abs(int(d)) + int(arc) / 60 + float(sec) / 3600)
        names[name.split("-")[0]] = (ra, dec)
    if len(names) != 4:
        raise ValueError("Missing Table 1 coordinates")
    controls = []
    positions = []
    for number, table in [
        (3, tables.split("Table 3.")[1].split("Table 4.")[0]),
        (4, tables.split("Table 4.")[1].split("Table 5.")[0]),
    ]:
        for line in table.splitlines():
            label = line.strip()
            if label in names:
                src = label
            if not label.startswith("Oct"):
                continue
            session = label.split()[0]
            pairs = PAIR.findall(line)
            if number == 3:
                if session not in ("Oct01", "Oct18"):
                    continue
                target = controls
                bands = BANDS
            else:
                target = positions
                bands = ("corona_free",) if "Corona-Free" in line else BANDS
            if len(pairs) != 2 * len(bands):
                raise ValueError(line)
            for i, (val, err) in enumerate(pairs):
                target.append(
                    (src, session, bands[i // 2], ("EW", "NS")[i % 2], val, err)
                )
    header = ["source", "session", "band", "axis", "position_mas", "error_mas"]
    write(out / "vlba_positions.csv", header, positions)
    write(out / "vlba_controls.csv", header, controls)
    return names, positions


def scans(path):
    rx = r"^(\d{3})\s+(\d\d:\d\d:\d\d)\s+(\S+)"
    seq = re.findall(rx, path.read_text(), re.M)
    mode = None
    for (day, start, source), (end_day, end, setup) in zip(
        seq[::2], seq[1::2], strict=True
    ):
        if setup != "-":
            mode = MODES[setup]

        def utc(d, s):
            return datetime.strptime("2005 " + d + " " + s, "%Y %j %H:%M:%S").replace(
                tzinfo=timezone.utc
            )

        a, b = utc(day, start), utc(end_day, end)
        if b <= a:
            raise ValueError("Invalid scan times")
        yield source.split("-")[0], mode, a + (b - a) / 2, (b - a).total_seconds()


def geometry(schedules, spk, names):
    basis = {}
    for src, (ra, dec) in names.items():
        a, d = np.radians([ra, dec])
        basis[src] = np.array(
            [
                [np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)],
                [-np.sin(a), np.cos(a), 0],
                [-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)],
            ]
        )
    all_records = []
    for f in schedules:
        pointings = [row for row in scans(f) if row[0] in names]
        session = pointings[0][2].strftime("Oct%d")
        emission = Time([row[2] for row in pointings], scale="utc").tdb.jd
        sun = (
            spk[0, 10].compute(emission)
            - spk[0, 3].compute(emission)
            - spk[3, 399].compute(emission)
        )
        distance = np.linalg.norm(sun, axis=0)
        sun = sun / distance
        split = pointings[0][2] + (pointings[-1][2] - pointings[0][2]) / 2
        for i, (src, band, t, duration) in enumerate(pointings):
            n, east, north = basis[src]
            v = sun[:, i]
            dot = np.dot(n, v)
            # Direction from observer to star, shifted away from the Sun.
            angle = (
                (dot * n - v) * float(2 * GM / C**2) * MAS / (distance[i] * (1 - dot))
            )
            offsets = (np.dot(east, angle), np.dot(north, angle))
            all_records.append((src, session, band, duration, offsets))
            if session == "Oct10":
                all_records.append(
                    (
                        src,
                        session + ("a" if t < split else "b"),
                        band,
                        duration,
                        offsets,
                    )
                )
    return all_records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("raw", "spk", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    opt = parser.parse_args()
    opt.out.mkdir(parents=True, exist_ok=True)
    names, positions = paper_tables(opt.raw / "vlba.txt", opt.out)
    schedules = [opt.raw / "vlba" / f"bf080{suffix}.sum" for suffix in "defghijk"]
    with SPK.open(str(opt.spk)) as kernel:
        records = geometry(schedules, kernel, names)

    def average(src, session, band):
        group = [
            (t, a) for s, day, f, t, a in records if (s, day, f) == (src, session, band)
        ]
        duration = sum(t for t, a in group)
        xy = sum(t * np.array(a) for t, a in group) / duration
        return xy, len(group), duration

    configs = {(r[0], r[1]) for r in positions} | {
        (src, day) for src in names if src != "J1304" for day in ("Oct01", "Oct18")
    }
    directions = []
    for src, day in sorted(configs):
        for band in BANDS:
            target, n, t = average(src, day, band)
            ref, rn, rt = average("J1304", day, band)
            diff = target - ref
            directions.append(
                (src, day, band, n, int(t), rn, int(rt), *(f"{x:.8f}" for x in diff))
            )
    write(
        opt.out / "vlba_geometry.csv",
        [
            "source",
            "session",
            "band",
            "target_scans",
            "target_sec",
            "ref_scans",
            "ref_sec",
            "EW_mas",
            "NS_mas",
        ],
        directions,
    )
    files = [(f, BASE + f.stem + "/" + f.name) for f in schedules] + [
        (opt.raw / "vlba.pdf", "https://arxiv.org/pdf/0904.3992"),
        (
            opt.spk,
            "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de430.bsp",
        ),
    ]
    write(
        opt.out / "vlba_archives.csv",
        ["file", "sha256", "url"],
        [(f.name, sha256(f.read_bytes()).hexdigest(), url) for f, url in files],
    )


if __name__ == "__main__":
    main()
