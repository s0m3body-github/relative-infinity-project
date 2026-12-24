"""Audit the isolated target against radial moments and optical lines before using collision data."""

import argparse
from math import fsum
from pathlib import Path

from ... import generate
from ..material_channels import capture
from . import atom, solve


def inspect(states, radius, seeded):
    folder = Path("build/hydrogen-spectral-target")
    cfg = (
        solve.configuration(states, radius, folder)
        if seeded
        else capture.configuration(states, folder, 1)
    )
    generate.initialize(cfg)
    grid, target = generate.GRID, generate.TARGET
    levels = []
    for o in target:
        if o.l != 1:
            continue
        energy = o.energy - target[0].energy
        norm = float(((target[0].wave * grid.r) @ o.wave) ** 2)
        f = (2 / 3) * energy * norm
        levels.append(
            dict(
                index=o.index,
                energy=o.energy,
                gap=energy,
                dipole_squared=norm,
                f=f,
                alpha=f / energy**2,
            )
        )
    u = target[0].wave
    r2 = grid.r**2
    responses = {}
    for label, l, shape, weight in (
        ("scalar_r2", 0, r2 - float((u * r2) @ u), 2),
        ("quadrupole", 2, r2, 2 / 5),
    ):
        responses[label] = fsum(
            weight * float(((u * shape) @ o.wave) ** 2) / (o.energy - target[0].energy)
            for o in target[1:]
            if o.l == l
        )
    return dict(
        count=states,
        bound_radius=radius,
        seeded=seeded,
        dipole_norm=fsum(x["dipole_squared"] for x in levels),
        oscillator_sum=fsum(x["f"] for x in levels),
        polarizability=fsum(x["alpha"] for x in levels),
        p_levels=levels,
        additional_static=responses,
        detected=[
            dict(l=o.l, radial_index=o.index, energy=o.energy)
            for o in target
            if o.index + o.l < 3
        ],
    )


def results():
    return dict(
        exact={k: float(v) for k, v in atom.response_moments().items()},
        exact_1s3p=atom.dipole_strength(3),
        exact_additional={
            k: float(v) for k, v in atom.additional_static_responses().items()
        },
        tail_probabilities={
            f"{n}{'spd'[l]}": atom.tail(n, l, 36) for n in (1, 2, 3) for l in range(n)
        },
        targets={
            f"n{n}-r{r}" + ("" if seed else "-old"): inspect(n, r, seed)
            for n, r, seed in [
                (34, 28, False),
                (36, 28, False),
                (6, 40, True),
                (7, 40, True),
                (8, 40, True),
                (12, 40, True),
                (34, 28, True),
                (34, 40, True),
                (36, 40, True),
            ]
        },
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--out", type=Path, default=Path(__file__).parent / "data" / "atoms.json"
    )
    args = p.parse_args()
    args.out.parent.mkdir(exist_ok=True, parents=True)
    generate.save_json(args.out, results())
