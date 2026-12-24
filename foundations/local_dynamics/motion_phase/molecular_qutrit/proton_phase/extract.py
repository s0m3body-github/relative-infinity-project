"""Reproduce the fixed complex window means from Keller and Maly v1.0."""

import argparse
import csv
import gzip
import hashlib
import io
from pathlib import Path
import struct
from urllib.request import urlopen
import numpy as np

HERE = Path(__file__).parent
VERSION = "5d6a6b88721f1188cf7d7a31cfbc99af4df04755"
REMOTE = f"https://raw.githubusercontent.com/thorstenmaly/2D_ODNP_Spectroscopy_DataRep/{VERSION}/"
WINDOWS = (*range(16), -4, -3, -2, -1)


def files(root, fetch):
    runs = {}
    with (HERE / "files.csv").open() as manifest:
        for record in csv.DictReader(manifest):
            rel = record["path"]
            p = root / rel
            if fetch and not p.exists():
                with urlopen(REMOTE + rel, timeout=60) as response:
                    data = response.read()
            else:
                data = p.read_bytes()
            digest = hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
            if digest != record["git_blob"] or len(data) != int(record["bytes"]):
                raise ValueError(f"Different release file: {rel}")
            if not p.exists():
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_bytes(data)
            runs.setdefault(record["run"], {})[p.name] = p
    return runs


def means(path):
    data = path.read_bytes()
    magic, code, nx, ny, nz, nq = struct.unpack("<12s5i", data[:32])
    if magic != b"SORPATAD1.1V" or (code, ny, nq) != (501, 128, 1):
        raise ValueError(f"Unexpected Prospa layout in {path}")
    # DNPLab's Prospa convention uses the negative of the second stored float.
    arr = np.frombuffer(data, "<c8", offset=32).reshape(nz, ny, nx)
    return np.stack(
        [
            arr[:, :, 32 * (j % (nx // 32)) : 32 * (j % (nx // 32) + 1)]
            .mean(axis=2, dtype=np.complex128)
            .conj()
            for j in WINDOWS
        ],
        axis=-1,
    )


def extract(root, out, fetch):
    runs = files(root, fetch)
    with out.open("wb") as file, gzip.GzipFile(
        fileobj=file, filename="", mode="wb", mtime=0
    ) as compressed, io.TextIOWrapper(compressed, newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            ["run", "group", "window"]
            + [
                k + "_" + ch
                for k in ("p0", "p1", "p2", "p3", "ref")
                for ch in ("i", "q")
            ]
        )
        for run, paths in sorted(runs.items()):
            if "data.3d" in paths:
                array = means(paths["data.3d"]).transpose(1, 2, 0)
                refs = means(paths["data1Pulse.2d"])[0]
            else:
                array = (
                    means(paths["data.2d"])[0]
                    .reshape(32, 4, len(WINDOWS))
                    .transpose(0, 2, 1)
                )
                refs = None
            for n, windows in enumerate(array):
                for w, vals in enumerate(windows):
                    cols = [v for z in vals for v in (z.real, z.imag)]
                    ref = refs[n, w] if refs is not None else None
                    writer.writerow(
                        [
                            run,
                            n,
                            WINDOWS[w],
                            *cols,
                            *(("", "") if ref is None else (ref.real, ref.imag)),
                        ]
                    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--download", action="store_true")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    extract(a.root, a.out, a.download)
