"""Reproduce the exact matter examples and the signed published free-fall comparisons."""

import argparse
import json
from fractions import Fraction
from pathlib import Path

from .controller import lift, reference_changes
from .exchange import closed_work, junctions, line_certificate, metric_eotvos
from .proper_time import clock_paths, direction_certificate, flight
from .recoil import diagnose, one_form
from .records import measured, transfer
from .scalar import chain


def study():
    return {
        "timelike_source": line_certificate((5, 3, 0, 0)),
        "null_source": line_certificate((1, 1, 0, 0)),
        "scattering": junctions(),
        "passive_rectangle_work": closed_work((1, 1), (Fraction(21, 20), 1)),
        "common_tensor_eotvos": metric_eotvos(),
        "clock_relabeling": reference_changes(),
        "clock_reservoirs": {str(k): lift(k, Fraction(1, 10)) for k in (4, 16, 64)},
        "uncharged_clock_reservoir": lift(4, 0, mass=3),
        "amplitude_field": chain(),
        "local_recoil": diagnose(),
        "clock_one_form": one_form(),
        "free_proper_time_clock": clock_paths(),
        "two_bodies_and_light": flight(),
        "unmatched_directions": direction_certificate(Fraction(1, 10000)),
        "measured": [measured("Be-Ti"), measured("Rb85-Rb87")],
        "composition_transfer": transfer(),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    path = p.parse_args().out
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(study(), default=str, indent=2, allow_nan=False) + "\n")
