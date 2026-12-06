"""Read the independent Curtin convergent close-coupling hydrogen excitation tables."""

import argparse
from bisect import bisect_left
import csv
from functools import cache
from hashlib import sha256
from math import exp, log
from pathlib import Path
from zipfile import ZipFile
from .contact import DATA

ARCHIVE = "26c6a2d91b658ab7a581c3b62b903161be26e9a3cd61ab1955e3caeadc181a84"
SOURCE = "Bray and Stelbovics, Phys. Rev. A 46, 6995 (1992), Curtin hydrogen CCC data archive, https://atom.curtin.edu.au/ccc-db/index.html"
STATES = ("2S", "2P", "3S", "3P", "3D")
TARGETS = (54.4, 55.0, 100.0, 200.0)


def extract(path):
    if sha256(path.read_bytes()).hexdigest() != ARCHIVE:
        raise ValueError("Check the version of the Curtin hydrogen archive")
    selected = {}
    with ZipFile(path) as archive:
        for state in STATES:
            lines = archive.read(state + ".1S").decode().splitlines()
            if "1S ->  " + state not in lines[0] or "a0^2" not in lines[0]:
                raise ValueError("Wrong incoming state or cross section unit")
            rows = {
                float(a): float(b)
                for a, b, *_ in (
                    line.split() for line in lines if line and not line.startswith("#")
                )
            }
            energies = sorted(rows)
            needed = set()
            for energy in TARGETS:
                idx = bisect_left(energies, energy)
                needed.update(energies[idx - 1 : idx + 1])
            selected[state] = {e: rows[e] for e in sorted(needed)}
    with (DATA / "ccc-ground.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["energy_eV", *(s.lower() for s in STATES)])
        for energy in selected["2S"]:
            writer.writerow([energy, *(selected[s][energy] for s in STATES)])


@cache
def interpolation(energy):
    with (DATA / "ccc-ground.csv").open() as stream:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    energies = [r["energy_eV"] for r in rows]
    if energy not in TARGETS:
        raise ValueError(
            "Only the four energies with original adjacent brackets are archived"
        )
    i = bisect_left(energies, energy)
    a, b = rows[i - 1 : i + 1]
    lo, hi = a["energy_eV"], b["energy_eV"]
    t = (energy - lo) / (hi - lo)
    u = log(energy / lo) / log(hi / lo)
    return dict(
        bracket=[lo, hi],
        endpoints=[a, b],
        linear={
            s.lower(): a[s.lower()] + t * (b[s.lower()] - a[s.lower()]) for s in STATES
        },
        loglog={
            s.lower(): exp((1 - u) * log(a[s.lower()]) + u * log(b[s.lower()]))
            for s in STATES
        },
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    extract(p.parse_args().archive)
