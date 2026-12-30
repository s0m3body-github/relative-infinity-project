"""Make trial-preserving spike windows from Russo et al.'s v1 processed archive."""
from array import array
from ast import literal_eval
import csv
from hashlib import md5, sha256
from io import StringIO
import json
from pathlib import Path
import re
from struct import unpack
import sys
from zipfile import ZipFile
from zlib import compress

HERE = Path(__file__).parent
ROOT = Path("build/agency-relay")
RAW = ROOT / "tmpOptoSharing.zip"
PANEL = HERE / "sessions.json"
MANIFEST = Path("rip_queue/datasets/agency-rebound.sha256")
DIGEST = "d22d3ef8b27a7bb856d5f126bf37e43a"


def read_vector(data, kind):
    if data[:8] != b"\x93NUMPY\x01\0" or sys.byteorder != "little":
        raise ValueError("use v1 NPY arrays and a little endian host")
    end = 10 + unpack("<H", data[8:10])[0]
    meta = literal_eval(data[10:end].decode("ascii"))
    vals = array("d" if kind == "<f8" else "q", data[end:])
    if meta["descr"] != kind or meta["shape"] != (len(vals),):
        raise ValueError(meta)
    return vals


def pack(entries, archive, prefix):
    info, data = [], bytearray()
    for folder in sorted({p.rsplit("/", 1)[0] for p in entries if p.endswith("_Trial.npy")}):
        probe, sweep, arm, _ = folder[len(prefix):].split("/")
        field = folder + "/SortedUnitsMetrics.csv"
        labels = {}
        if field in entries:
            for row in csv.DictReader(StringIO(archive.read(field).decode("utf8"))):
                key = int(row["cluster_id"])
                if key in labels:
                    raise ValueError("duplicate unit label")
                labels[key] = row.get("area", "")
        for name in sorted(p for p in entries if p.startswith(folder + "/") and p.endswith("_Trial.npy")):
            unit = int(re.fullmatch(r"Unit (\d+)_Trial.npy", name.split("/")[-1])[1])
            trials = read_vector(archive.read(name), "<i8")
            times = read_vector(archive.read(name.replace("_Trial.npy", "_SpikeLatencies.npy")), "<f8")
            if len(trials) != len(times):
                raise ValueError(name)
            # Store original latencies, their trial IDs and every observed trial
            # identifier, including trials with no spikes in this excerpt.
            keep = [i for i, t in enumerate(times) if -.5 <= t < .4]
            info.append([probe, sweep, arm, unit, labels.get(unit, ""), sorted(set(trials)), len(keep)])
            data.extend(array("d", (times[i] for i in keep)).tobytes())
            data.extend(array("q", (trials[i] for i in keep)).tobytes())
    return json.dumps(info, separators=(",", ":")).encode() + b"\n" + data


def prepare():
    digest = md5(usedforsecurity=False)
    with RAW.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            digest.update(chunk)
    if digest.hexdigest() != DIGEST:
        raise ValueError("archive differs from Figshare file 52456058")
    panel, lines = [], []
    with ZipFile(RAW) as archive:
        names = set(archive.namelist())
        for idx, prefix in enumerate(sorted(p for p in names if p.count("/") == 3 and p.endswith("/"))):
            _, animal, session, _ = prefix.split("/")
            entries = {p for p in names if p.startswith(prefix)}
            if {n.replace("_Trial.npy", "_SpikeLatencies.npy") for n in entries if n.endswith("_Trial.npy")} != {
                    n for n in entries if n.endswith("_SpikeLatencies.npy")}:
                raise ValueError("unmatched spike and trial files")
            payload = pack(entries, archive, prefix)
            file = ROOT / f"spikes{idx:02d}.bin"
            blob = compress(payload, 3)
            file.write_bytes(blob)
            panel.append(dict(animal=animal, session=session, file=str(file),
                              sha256=sha256(payload).hexdigest()))
            lines.append(f"{sha256(blob).hexdigest()}  {file}\n")
            print(session, file, flush=True)
    PANEL.write_text(json.dumps(panel, indent=2) + "\n")
    MANIFEST.write_text("".join(lines))


if __name__ == "__main__":
    prepare()
