"""Retrieve the exact source files listed in the spectral-aging manifest."""

import argparse
import csv
import hashlib
import tempfile
from pathlib import Path
from shutil import copyfileobj
from urllib.request import urlopen


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def download(directory):
    directory.mkdir(parents=True, exist_ok=True)
    with Path(__file__).with_name("sources.csv").open() as manifest:
        for row in csv.DictReader(manifest):
            target = directory / row["file"]
            if target.exists() and digest(target) == row["sha256"]:
                continue
            with tempfile.NamedTemporaryFile(dir=directory, delete=False) as stream:
                temporary = Path(stream.name)
            try:
                with (
                    urlopen(row["url"], timeout=90) as response,
                    temporary.open("wb") as stream,
                ):
                    copyfileobj(response, stream)
                if digest(temporary) != row["sha256"]:
                    raise ValueError(f"Source checksum mismatch for {target.name}")
                temporary.replace(target)
            finally:
                temporary.unlink(missing_ok=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    download(parser.parse_args().directory)
