"""Reproduce the charged binding and terrestrial comparisons from the archived inputs."""

import argparse
import json
from fractions import Fraction
from pathlib import Path

from simulator.evidence import rows

from .constants import DATA, DEUTERON_U, EV_PER_U
from .dynamics import boosts, dilation
from .flux import loop_test
from .open_charge import compare_heights
from .records import IONS, mass_record, mass_transfer
from .separation import separation_work
from .shells import gravitation, rb_k_fall


def plateau_changes():
    data = rows(DATA / "fsu_plateaus.csv")
    output = []
    origin = Fraction(".999231659")

    def jump(first, second):
        before = origin + Fraction(first) / 10**10
        after = origin + Fraction(second) / 10**10
        return (
            float((after - before) * 10**10),
            float(DEUTERON_U * EV_PER_U * (1 / before - 1 / after)),
        )

    for ion in ("1", "2", "3"):
        early, late = [r for r in data if r["ion"] == ion]
        middle, energy = jump(early["center"], late["center"])
        output.append(
            {
                "ion": ion,
                "central_jump_in_1e-10": middle,
                "central_apparent_released_eV": energy,
                "visible_ink_jump_interval_in_1e-10": [
                    jump(early["high"], late["low"])[0],
                    jump(early["low"], late["high"])[0],
                ],
            }
        )
    return output


def study():
    return {
        "boosts": boosts(),
        "dilation": dilation(),
        "electric_flux": loop_test(),
        "separation_work": {
            k: separation_work(c)
            for k, c in {"balanced": Fraction(0), "contact": Fraction(2, 7)}.items()
        },
        "finite_charge_work": {
            name: compare_heights(*coeff)
            for name, coeff in {
                "balanced": (Fraction(0),),
                "endpoint": (Fraction(2, 7),),
                "phase_hop": (Fraction(0), Fraction(1, 11)),
            }.items()
        },
        "molecular_records": [mass_record(j) for j in IONS],
        "mass_transfer": mass_transfer(),
        "same_ion_plateaus": plateau_changes(),
        "shell_gravity": gravitation(),
        "rb_k": rb_k_fall(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(study(), indent=2, default=str) + "\n")
