"""Download the HDF5 objects used in the published Fig. 3c plotting programs."""

import hashlib
import os
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen

REV = "1e20cfe7f090b13a0b8571629b83691987da8171"
REPO = f"Qcrew/Valadares-NC-ODT/{REV}/fig3"
RAW = f"https://raw.githubusercontent.com/{REPO}"
MEDIA = f"https://media.githubusercontent.com/media/{REPO}/data"
BLOCK = 4 * 1024**2


def get(url, headers=None):
    for attempt in range(4):
        try:
            with urlopen(Request(url, headers=headers or {}), timeout=45) as r:
                return r.read(), r.headers
        except OSError:
            if attempt == 3:
                raise


def hash_file(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def download(target, name, size):
    tmp = target.with_suffix(".partial")
    with tmp.open("w+b") as out:
        out.truncate(size)

        def part(start):
            end = min(start + BLOCK, size) - 1
            span = f"{start}-{end}"
            data, headers = get(
                f"{MEDIA}/{name}?bytes={span}", {"Range": f"bytes={span}"}
            )
            if (
                headers.get("Content-Range") != f"bytes {span}/{size}"
                or len(data) != end - start + 1
            ):
                raise ValueError(f"Unexpected range for {name} at {span}")
            if os.pwrite(out.fileno(), data, start) != len(data):
                raise OSError("Incomplete local write")

        with ThreadPoolExecutor(8) as threads:
            list(threads.map(part, range(0, size, BLOCK)))
    return tmp


def fetch(folder):
    folder.mkdir(parents=True, exist_ok=True)
    for method in ["wigner", "char"]:
        program, _ = get(f"{RAW}/plot_fig3c_{method}.py")
        for name in re.findall(r"/data/([\w.]+\.h5)", program.decode()):
            pointer, _ = get(f"{RAW}/data/{name}")
            sha, size = re.search(rb"oid sha256:(\w+)\s+size (\d+)", pointer).groups()
            size = int(size)
            target = folder / name
            if target.exists() and hash_file(target) == sha.decode():
                continue
            tmp = download(target, name, size)
            if hash_file(tmp) != sha.decode():
                raise ValueError(f"Checksum mismatch for {name}")
            tmp.replace(target)
            print(f"Verified {name}", flush=True)


if __name__ == "__main__":
    fetch(Path(sys.argv[1]))
