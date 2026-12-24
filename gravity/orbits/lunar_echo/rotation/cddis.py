"""Retrieve the ILRS monthly CRD v2 station releases from NASA's anonymous FTPS service."""

import argparse
import re
import ssl
import time
from concurrent.futures import ThreadPoolExecutor
from ftplib import FTP_TLS, all_errors, error_perm
from hashlib import sha512
from io import BytesIO
from pathlib import Path

from .archive import TARGETS

HOST = "gdc.cddis.eosdis.nasa.gov"


def retrieve(spec):
    target, year, folder = spec
    directory = f"/pub/slr/data/npt_crd_v2/{target}/{year}"
    pattern = re.compile(rf"{target}_{year}(\d{{2}})\.np2$")
    for attempt in range(5):
        try:
            with FTP_TLS(HOST, timeout=35, context=ssl.create_default_context()) as ftp:
                ftp.login()
                ftp.prot_p()
                try:
                    ftp.cwd(directory)
                except error_perm as exc:
                    if str(exc).startswith("550"):
                        return 0
                    raise
                hashes = BytesIO()
                ftp.retrbinary("RETR SHA512SUMS", hashes.write)
                names = {}
                for line in hashes.getvalue().decode().splitlines():
                    fields = line.split()
                    if len(fields) == 2:
                        name = Path(fields[1].lstrip("*")).name
                        if pattern.fullmatch(name) and (
                            year != 2024 or name.endswith("01.np2")
                        ):
                            names[name] = fields[0]
                for name, checksum in names.items():
                    path = folder / name
                    if (
                        path.exists()
                        and sha512(path.read_bytes()).hexdigest() == checksum
                    ):
                        continue
                    buf = BytesIO()
                    ftp.retrbinary("RETR " + name, buf.write)
                    raw = buf.getvalue()
                    if sha512(raw).hexdigest() != checksum:
                        raise ValueError(f"Checksum failed for {name}")
                    path.write_bytes(raw)
            return len(names)
        except all_errors:
            if attempt == 4:
                raise
            time.sleep(2**attempt)


def download(folder):
    folder.mkdir(parents=True, exist_ok=True)
    jobs = [
        (target, y, folder)
        for y in [2021, 2022, 2023, 2024, 2019, 2020, *range(2006, 2019)]
        for target in TARGETS
    ]
    with ThreadPoolExecutor(5) as pool:
        for (target, y, _), count in zip(jobs, pool.map(retrieve, jobs)):
            print(target, y, count, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/lunar-rotation/cddis"))
    download(parser.parse_args().out)
