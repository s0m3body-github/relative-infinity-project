"""The absolute optical normalization and the older electron result at the same energy."""

import csv
from functools import cache
from math import pi
from .detector import DATA


@cache
def table():
    with (DATA / "james1997.csv").open() as stream:
        return {
            (r["table"], float(r["energy_eV"])): [
                float(r["preferred_pi_a0_squared"]) * pi,
                (
                    float(r["bethe_fano_pi_a0_squared"]) * pi
                    if r["bethe_fano_pi_a0_squared"]
                    else None
                ),
            ]
            for r in csv.DictReader(stream)
        }


def compatibility():
    james = table()["III", 54.4][0]
    width = 0.1 * james
    williams, w = 2.79, 0.24
    k = (williams - james) / (width + w)
    gap = williams - w - 1.10 * james
    return dict(
        james=james,
        williams=williams,
        james_interval=[james - width, james + width],
        williams_interval=[williams - w, williams + w],
        gap=gap,
        minimum_width_multiplier=k,
        minimax_value=james + k * width,
        minimum_optical_relative_width=(williams - w) / james - 1,
        alternate_scale_gap=williams - w - 1.048 * 1.10 * james,
    )
