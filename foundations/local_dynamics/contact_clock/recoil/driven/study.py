"""Generate the rational clock, momentum and radiation record for the prepared experiment."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

from . import reflection
from .contact import finite_contact
from .echo import binned_rational, centroid_bound, clock, third_witness, vacuum_cut
from .radiation import far_record, flux
from .recoil_bound import absorption, error_budget
from .source import CENTER, A, ledger


def study():
    variants = {}
    for name, e in (("minimal", 0), ("tidal_contact", Q(1, 64))):
        result = clock(e)
        energy, hemisphere = flux(e)
        sides = [
            far_record((Q(i, 169), Q(j, 169)), e) for i, j in ((120, 119), (119, 120))
        ]
        variants[name] = {
            "clock": result,
            "clock_rounded_outward": outward(*result["bounds"]),
            "normalized_optical_orientations": sides,
            "radiated_energy": energy,
            "radiated_energy_display": float(energy),
            "outward_x_momentum_halves": [hemisphere, -hemisphere],
        }
    minimal = variants["minimal"]["clock"]
    rational_value = sum(minimal["rational_light_clock_motion"])
    eps = Q(1, 10**9)
    budget = error_budget(eps)
    contact = finite_contact()
    grids = [
        {
            "bins": n,
            "signed_clock_discretization_error": binned_rational(n) - rational_value,
            "analytic_bound": centroid_bound(n),
        }
        for n in (4, 16, 32, 64, 128)
    ]
    for row in grids:
        assert abs(row["signed_clock_discretization_error"]) <= row["analytic_bound"]
    return {
        "branches": variants,
        "three_reservoir_contact": {
            **contact,
            "leading_rounded_outward": outward(*contact["leading_bounds"]),
            "finite_recoil_rounded_outward": outward(
                contact["lower_at_fixed_recoil"], contact["upper_at_fixed_recoil"]
            ),
        },
        "elastic_source": {
            "clock": reflection.clock(),
            "clock_rounded_outward": outward(*reflection.clock()["bounds"]),
            "during_drive": reflection.ledger(Q(1, 2)),
            "complete": reflection.ledger(1),
        },
        "grids": grids,
        "coasting_drive_off": clock(drive=False),
        "fixed_recoil_ratio": budget,
        "nonzero_recoil_enclosures": {
            k: outward(
                v["clock"]["bounds"][0] - budget["clock_bound"],
                v["clock"]["bounds"][1] + budget["clock_bound"],
            )
            for k, v in variants.items()
        },
        "mechanical_cut": {
            str(t): ledger(t, A / 2) for t in (Q(1, 4), Q(1, 2), Q(3, 4), Q(7, 8))
        },
        "exact_absorber_at_central_launch_median": absorption(CENTER, eps),
        "harmonic_vacuum_cut": vacuum_cut(),
        "equal_lower_moments": third_witness(),
    }


def outward(low, high):
    scale = 10**14

    def fmt(i):
        return ("-" if i < 0 else "") + f"{abs(i) // scale}.{abs(i) % scale:014d}"

    return [fmt(low * scale // 1), fmt(-((-high * scale) // 1))]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    target = p.parse_args().out
    result = json.dumps(study(), indent=2, default=str) + "\n"
    if target:
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(result)
    else:
        print(result, end="")
