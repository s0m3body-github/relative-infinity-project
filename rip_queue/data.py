"""Read and verify immutable numerical input manifests on either machine."""

import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import tempfile

DATA_TYPES = {
    ".bpc",
    ".bsp",
    ".json",
    ".jsonl",
    ".csv",
    ".dat",
    ".txt",
    ".fits",
    ".npz",
    ".xlsx",
    ".png",
    ".pdf",
    ".bin",
    ".tsv",
    ".h5",
}
NAME = re.compile(r"[a-z][a-z0-9-]{0,62}")


def atomic(path, content, *, mode=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        tmp = Path(f.name)
        try:
            if mode is not None:
                os.fchmod(f.fileno(), mode)
            f.write(content)
            f.flush()
            os.fsync(f.fileno())
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise
    tmp.replace(path)
    fd = os.open(path.parent, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def save(path, value, *, mode=None):
    atomic(
        path,
        (json.dumps(value, allow_nan=False, separators=(",", ":")) + "\n").encode(),
        mode=mode,
    )


def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def members(manifest):
    result = {}
    for line in Path(manifest).read_text().splitlines():
        digest, sep, name = line.partition("  ")
        p = PurePosixPath(name)
        if not (
            sep
            and re.fullmatch(r"[a-f0-9]{64}", digest)
            and name == str(p)
            and not p.is_absolute()
            and all(
                part not in (".", "..") and not part.startswith(".") for part in p.parts
            )
            and p.suffix.lower() in DATA_TYPES
            and name not in result
        ):
            raise ValueError(f"Invalid data manifest entry in {manifest}")
        result[name] = digest
    if not result:
        raise ValueError("Empty data manifest")
    return result


def publish(manifest, store):
    digest = sha(manifest)
    final = store / digest
    if (final / "verified.json").is_file():
        return
    staging = store / ("incoming-" + digest)
    total = 0
    expected = members(manifest)
    files = staging / "files"
    actual = {
        str(f.relative_to(files))
        for f in files.rglob("*")
        if not f.is_dir() or f.is_symlink()
    }
    if actual != set(expected):
        raise ValueError("Staging membership differs from the declared input set")
    for name, checksum in expected.items():
        p = files / name
        if (
            p.resolve() != files.resolve() / name
            or not p.is_file()
            or sha(p) != checksum
        ):
            raise ValueError(f"Input differs from manifest: {name}")
        total += p.stat().st_size
    save(
        staging / "verified.json", dict(sha256=digest, files=len(expected), bytes=total)
    )
    (staging / "verified.json").chmod(0o644)
    staging.rename(final)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest", type=Path)
    p.add_argument("store", type=Path)
    a = p.parse_args()
    publish(a.manifest, a.store)
