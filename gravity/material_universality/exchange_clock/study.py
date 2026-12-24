"""Reproduce the finite clock, composite-spectrum controls and three paired readouts."""

import argparse
import json
from fractions import Fraction as F
from pathlib import Path

from .cadence import limit
from .carrier import (
    dispersion_certificate,
    finite_clock,
    interface,
    interface_front,
    lattice_interface,
)
from .hidden import closed_pair, witness
from .ports import port_test
from .records import endpoint_transfer, fiber_bands, held_atom, pound_snider
from .spectrum import composite_control
from .stream import stream_check


def study():
    scattering = []
    for mass in (2, 3):
        for cadence in (F(1, 8), F(1, 32), F(1, 128), F(1, 104), F(1, 416)):
            row = lattice_interface(cadence, mass)
            scattering.append(
                {
                    "mass": mass,
                    "cadence": cadence,
                    **{k: [v.low, v.high] for k, v in row.items()},
                }
            )
    fronts = []
    for mass in (0, 2, 3):
        front = interface_front(1, mass)
        p = front.pop("first_probability")
        fronts.append(dict(mass=mass, **front, first_probability=[p.low, p.high]))
    return {
        "port_matching": port_test(),
        "streamed_amplitudes": stream_check(),
        "moving_tag": [
            dict(mass_turns=a, momentum_turns=b, **finite_clock(a, b))
            for a, b in ((F(1, 10), F(1, 12)), (F(1, 16), F(1, 4)), (F(1, 20), 0))
        ],
        "phase_bound": dispersion_certificate(F(1, 10**5)),
        "ray_interface": interface(),
        "finite_interface": scattering,
        "first_receiver_events": fronts,
        "hidden_preparations": witness(),
        "closed_source_and_probe": closed_pair(),
        "complete_rest_spectrum": composite_control(),
        "conditional_rubidium_cadence": limit(),
        "pound_snider": pound_snider(),
        "held_atom": held_atom(),
        "endpoint_transfer": endpoint_transfer(),
        "optical_loops": fiber_bands(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    path = parser.parse_args().out
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(study(), default=str, indent=2, allow_nan=False) + "\n")
