"""Integrate the outgoing electron while retaining each atomic magnetic population."""

from functools import cache
from math import fsum, pi, sqrt
from pathlib import Path
from ... import readout
from ..material_channels import model
from ..orbital_mixing import quench

HERE = Path(__file__).parent
DATA = HERE / "data"


def coefficient(l, m, J, j, ki, k):
    return (
        sqrt(pi * (2 * J + 1))
        / (1j * sqrt(ki * k))
        * 1j ** (J - j)
        * readout.cg(l, m, j, -m, J)
    )


@cache
def populations(count, kind, strength, energy, order=512):
    if kind not in ("raw", "coulomb", *model.DIPOLE_CONTACTS):
        raise ValueError(
            "This detector accepts the constant-strength material contacts and the raw control"
        )
    d = readout.archive(DATA / f"magnetic{count}-{energy:g}.json")
    e = str(float(energy))
    at55 = energy == 55
    data = quench.extra(count) if at55 else model.material(count)
    blocks = {}
    for key, rows in d["born"].items():
        if at55:
            waves, _ = model.update(
                data, data["partials"][e][key], kind, strength, dipole=data["dipoles"][key]
            )
        else:
            waves, _ = model.update_sector(data, e, key, kind, strength)
        blocks[int(key)] = [(a, j, waves[a,j], first) for a, j, first in rows]
    return from_columns(d, d["projectors"][str(order)], blocks)


def from_columns(d, proj, blocks):
    # Levels with the same outgoing electron j and m interfere before the angular integral.
    corrections = {}
    for J, rows in blocks.items():
        for a, j, spins, first in rows:
            l = d["targets"][str(a)][0]
            for m in range(min(l, j) + 1):
                c = coefficient(l, m, J, j, d["ki"], d["k"][str(a)])
                pair = corrections.setdefault((a, m, j), [0j, 0j])
                for s in (0, 1):
                    pair[s] += c * (spins[s] - 1j * first)
    result = {}
    for key, (l, idx) in d["targets"].items():
        orbital = f"{l+idx+1}{'spd'[l]}"
        result[orbital] = []
        for m, q in enumerate(proj[key]):
            terms = [q["total"]]
            for j, (r, i) in enumerate(q["waves"]):
                for w, z in zip(
                    readout.SPIN_WEIGHTS,
                    corrections.get((int(key), m, j), (0j, 0j)),
                    strict=True,
                ):
                    terms.append(
                        w * (abs(z) ** 2 + 2 * (complex(r, i).conjugate() * z).real)
                    )
            result[orbital].append(d["k"][key] / d["ki"] * fsum(terms))
    return result


def total(population):
    return population[0] + 2 * fsum(population[1:])
