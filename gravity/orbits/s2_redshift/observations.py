"""The machine-readable Do et al. spectra and sky positions in their published units."""

from dataclasses import dataclass
from hashlib import md5
from pathlib import Path

DATA = Path(__file__).with_name("data")
SOURCE = "https://authors.library.caltech.edu/records/sgk8r-c8d85"


def _rows(which, digest):
    raw = (DATA / f"aav8137_Data_S{which}.txt").read_bytes()
    if md5(raw).hexdigest() != digest:
        raise ValueError("The reduced data differ from the authors' archived files.")
    return [s.split() for s in raw.decode().splitlines() if s.strip()]


@dataclass(frozen=True)
class Spectrum:
    date: str
    mjd: float
    instrument: str
    velocity: float
    sigma: float


def spectra():
    result = []
    for r in _rows(1, "ee8e77fe34375f7ecf7c6414a210b19b"):
        i = next(i for i in range(3, len(r)) if r[i][0].isalpha())
        result.append(
            Spectrum(r[0], float(r[2]), r[i], float(r[i - 1]), float(r[i - 2]))
        )
    return result


def positions():
    return [
        (r[0], *map(float, r[1:])) for r in _rows(2, "e7bce3378c7505990258e2233f6a9d16")
    ]
