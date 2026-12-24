"""Write 2025 station metadata for prediction, or observations for the subsequent score."""

import argparse
import csv
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from ..rotation.archive import TARGETS, crd
from ..rotation.cddis import HOST, retrieve

WORK = Path("build/lunar-interior")
FIELDS = ["utc", "target", "pressure_hpa", "temperature_c", "humidity_pct"]


def run(folder, out, observations=False, download=False):
    folder.mkdir(exist_ok=True, parents=True)
    if download:
        with ThreadPoolExecutor(5) as pool:
            list(pool.map(retrieve, [(t, 2025, folder) for t in TARGETS]))
    out.mkdir(exist_ok=True, parents=True)
    records, hashes = {}, {}
    for file in sorted(folder.glob("*_2025??.np2")):
        content = file.read_bytes()
        hashes[file.name] = hashlib.sha256(content).hexdigest()
        info = {}
        for pt, rank in crd(content, info, preserve_missing_error=True):
            if pt.utc[:4] != "2025":
                continue
            detail = info[pt.utc, pt.target]
            session = (pt.target, detail["start"], detail["end"], pt.utc)
            if (
                session in records
                and rank == records[session][0]
                and pt != records[session][1]
            ):
                raise ValueError("Inconsistent station release")
            if session not in records or rank > records[session][0]:
                records[session] = (rank, pt, detail)
    ordered = sorted(
        records.values(), key=lambda entry: (entry[1].utc, entry[1].target)
    )
    if len(ordered) != 286 or len({(p.utc, p.target) for _, p, _ in ordered}) != len(
        ordered
    ):
        raise ValueError("CDDIS coverage changed from the recorded edition")
    name = "observations.csv" if observations else "epochs.csv"
    with (out / name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            FIELDS
            + (
                ["roundtrip_s", "error_ps", "shot_rms_ps", "shots"]
                if observations
                else []
            )
        )
        for _, p, d in ordered:
            values = [getattr(p, k) for k in FIELDS]
            if observations:
                values.extend((p.time_s, p.error_ps, d["bin_rms_ps"], d["shots"]))
            writer.writerow(values)
    (out / "archive.json").write_text(
        json.dumps(
            {
                "host": HOST,
                "directory": "/pub/slr/data/npt_crd_v2/{target}/2025",
                "sha256": hashes,
                "unique_observing_runs": len({k[:3] for k in records}),
                "count": len(records),
                "missing_point_errors": sum(p.error_ps is None for _, p, _ in ordered),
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
