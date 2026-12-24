"""Recover the exposures in the released J1738+0333 EPTA timing fit and bound symmetric averaging."""

import argparse
import csv
import json
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from statistics import median
from urllib.parse import quote
from urllib.request import urlopen

from gravity.field_equations.hajduch import pi_bounds

REVISION = "2911d0e52e0c8a4e528c4e3aa46b868ced1910e8"
FOLDER = "EPTA-DR2/DR2full/J1738+0333/"
BASE = "https://gitlab.in2p3.fr/api/v4/projects/epta%2Fepta-dr2/repository/files/"


def audit(archive):
    def source(name):
        path = archive / name
        if not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            with urlopen(
                BASE + quote(FOLDER + name, safe="") + "/raw?ref=" + REVISION,
                timeout=45,
            ) as remote:
                path.write_bytes(remote.read())
        return path.read_text().splitlines()

    pars = {q[0]: q[1:] for line in source("J1738+0333.par") if (q := line.split())}
    groups = defaultdict(list)
    files = [
        q[1]
        for line in source("J1738+0333_all.tim")
        if (q := line.split()) and q[0] == "INCLUDE"
    ]
    for name in files:
        for line in source(name):
            # TEMPO also accepts C immediately before a commented file name in column one.
            q = line.split()
            if line.startswith("C") or "-sys" not in q or q[0] == "FORMAT":
                continue
            duration = F(q[q.index("-tobs") + 1]) if "-tobs" in q else None
            groups[q[q.index("-sys") + 1]].append((F(q[2]), duration))
    count = sum(map(len, groups.values()))
    if count != int(pars["NTOA"][0]):
        raise ValueError("Timing rows differ from the released fitted control count")
    records = []
    for name, rows in sorted(groups.items()):
        times, durations = zip(*rows, strict=True)
        seconds = [v for v in durations if v is not None]
        records.append(
            {
                "backend": name,
                "arrivals": len(rows),
                "with_duration": len(seconds),
                "first_mjd": float(min(times)),
                "last_mjd": float(max(times)),
                "minimum_s": float(min(seconds)) if seconds else None,
                "median_s": float(median(seconds)) if seconds else None,
                "maximum_s": float(max(seconds)) if seconds else None,
            }
        )
    period = 86400 * F(pars["PB"][0])
    epoch = F(pars["TASC"][0])
    pi_hi = pi_bounds(10**12)[1]
    upper = F(0)
    known = 0
    for rows in groups.values():
        for mjd, duration in rows:
            if duration is None:
                continue
            known += 1
            # A one-day allowance covers terrestrial clock and Solar-system barycentring offsets.
            baseline = (abs(mjd - epoch) - 1) * 86400
            if baseline <= duration / 2:
                raise ValueError(
                    "Secular-envelope bound needs a separated reference epoch"
                )
            upper = max(
                upper,
                (pi_hi * duration / period) ** 2 / 6
                + duration / (2 * baseline)
                + duration**2 / (12 * baseline**2),
            )
    return records, {
        "revision": REVISION,
        "arrivals": count,
        "with_duration": known,
        "without_duration": count - known,
        "par_apparent_fs_s": float(F(pars["PBDOT"][0]) * 10**15),
        "par_sd_fs_s": float(F(pars["PBDOT"][2]) * 10**15),
        "isolated_secular_harmonic_relative_to_envelope_upper": str(upper),
        "upper_percent_display": float(100 * upper),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    rows, summary = audit(args.archive)
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / "epta-exposures.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (args.out / "epta-summary.json").write_text(json.dumps(summary, indent=2) + "\n")
