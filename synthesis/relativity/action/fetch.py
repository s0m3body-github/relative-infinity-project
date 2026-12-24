"""Fetch the public six-year timing inputs only if absent. Decline changed bytes."""

import hashlib
from pathlib import Path
import subprocess
import tarfile
from tempfile import NamedTemporaryFile

HERE = Path(__file__).parent
BUILD = HERE.parents[2] / "build/double-action"
URL = "https://data-portal.hpc.swin.edu.au/dataset/f8f904e1-f721-450b-8947-82938e95b851/resource/34112e1d-cf63-4127-92f5-4abba2635e24/download/timing.tar.gz"
CLOCKS = "https://raw.githubusercontent.com/ipta/pulsar-clock-corrections/c805c2f6cdf671cbe70f314df735c4dfa108a704/"
JPL = "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de435.bsp"
MEMBERS = {
    "archive.par": "timing/J1757-1854_PAPER2_2022_GBT_PARKES_DDH_SBNJ_1CS.par",
    "archive.tim": "timing/J1757-1854_PARKES_GBT_2022_SBNJ_1CS.tim",
}


def obtain(dest, url, digest):
    def check(p):
        with p.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != digest:
                raise ValueError(f"mismatched {dest}")

    if dest.exists():
        check(dest)
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=dest.parent, delete=False) as f:
        path = Path(f.name)
    try:
        if url:
            subprocess.run(
                [
                    "curl",
                    "-fsSL",
                    "--retry",
                    "2",
                    "--max-time",
                    "900",
                    url,
                    "-o",
                    str(path),
                ],
                check=True,
            )
        else:
            with tarfile.open(BUILD / "timing.tar.gz", "r:gz") as t:
                member = t.getmember(MEMBERS[dest.name])
                if not member.isfile() or member.size > 4_000_000:
                    raise ValueError("unexpected archive member")
                path.write_bytes(t.extractfile(member).read())
        check(path)
        path.replace(dest)
    finally:
        path.unlink(missing_ok=True)


def main():
    hashes = {
        name: digest
        for digest, name in (
            r.split() for r in (HERE / "inputs.sha256").read_text().splitlines()
        )
    }
    urls = {
        "timing.tar.gz": URL,
        "de435.bsp": JPL,
        "clocks/time_gbt.dat": CLOCKS + "tempo/clock/time_gbt.dat",
        "clocks/pks2gps.clk": CLOCKS + "T2runtime/clock/pks2gps.clk",
        "clocks/gps2utc.clk": CLOCKS + "T2runtime/clock/gps2utc.clk",
    }
    for key in [*urls, *MEMBERS]:
        obtain(BUILD / key, urls.get(key), hashes[key])


if __name__ == "__main__":
    main()
