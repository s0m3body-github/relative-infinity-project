"""Reproduce the exact material slabs, the nonuniform field step and the orbit comparison."""

import argparse
import json
from fractions import Fraction as F
from pathlib import Path

from gravity.clock_state_weight.transport import check_edge
from gravity.quantum_exchange.hydrogen_source.atom import virial_energies
from gravity.static_fields.finite_gravity import rational
from quantum.electron_current.field_analysis import outward

from . import curved_step, orbit, rotor, tides
from .records import free_fall


def coulomb_levels():
    """Binding contribution in reduced Hartrees from independently integrated radial functions."""
    result = {}
    for level, name in [((1, 0), "1s"), ((2, 0), "2s"), ((2, 1), "2p"), ((3, 2), "3d")]:
        kinetic, potential = virial_energies(level)
        energy = kinetic + potential
        trace = 2 * kinetic + potential
        result[name] = {
            "kinetic": kinetic,
            "potential": potential,
            "stress_trace": trace,
            "inertial_binding": energy,
            "passive_binding": energy + trace,
            "omit_field_stress": energy + 2 * kinetic,
        }
    return result


def clock_and_work(mass, gap, common_shift, lapse):
    """Two stationary sites with equal proper gaps and an optional species-wide offset."""
    mass, gap, common_shift, lapse = map(rational, (mass, gap, common_shift, lapse))
    changed_mass = mass + common_shift * (lapse - 1)
    if min(mass, changed_mass, gap, lapse) <= 0 or lapse == 1:
        raise ValueError(
            "Require positive energies, a positive gap and a distinct lapse"
        )
    work, _ = check_edge(F(1), lapse, mass, changed_mass, gap, gap)
    return {
        "coordinate_gaps": (gap, lapse * gap),
        "finite_work_ratio": work / ((lapse - 1) * mass),
        "local_weight_ratio": 1 + common_shift / mass,
    }


def reproduce(out):
    out.mkdir(parents=True, exist_ok=True)
    slabs = {}
    for name, rotation in (("slow", ()), ("fast", rotor.FAST_ROTATION)):
        row = rotor.fixture(rotation=rotation)
        row["metric_edge_loads"] = {
            f"{i}-{j}": v for (i, j), v in row["metric_edge_loads"].items()
        }
        slabs[name] = row
    orientations = {
        "positive": tides.response(),
        "negative": tides.response(sine=F(-4, 5)),
        "half_radius": tides.response(radius=F(1, 2)),
    }
    steps = []
    for order in (2, 3):
        for strength in (0.001, 0.0001, 0.00001):
            positive = curved_step.evolve(strength, order=order)
            negative = curved_step.evolve(-strength, order=order)
            steps.append(
                {
                    "positive": positive,
                    "negative": negative,
                    "symmetric_torque_coefficient": (
                        positive["torque"] - negative["torque"]
                    )
                    / (2 * strength),
                }
            )
    circuits = []
    for sectors in (12, 24, 48, 96, 192, 384):
        row = orbit.circuit(0.12, sectors)
        row["radian_bounds"] = outward(
            *orbit.angle_bounds(F(3, 25), sectors), places=17
        )
        circuits.append(row)
    flights = []
    for sectors in (4096, 2**26, 2**27):
        flights.append(
            {
                "sectors": sectors,
                "uncorrected_mas_year": outward(*orbit.flight_bounds(sectors)),
                "flat_referenced_mas_year": outward(
                    *orbit.flight_bounds(sectors, flat_reference=True)
                ),
            }
        )
    from ..records import report

    gpb = report()
    results = {
        "units": "c = 1, unit radius and unit endpoint rest mass for the reference rotor",
        "slabs": slabs,
        "clock_preserving_offset": {
            "ordinary": clock_and_work(3, F(1, 5), 0, F(101, 100)),
            "shifted": clock_and_work(2, F(1, 5), F(1, 10), F(101, 100)),
        },
        "coulomb_reduced_hartrees": coulomb_levels(),
        "linear_tides": orientations,
        "curved_material_steps": steps,
        "circular_benchmark": circuits,
        "flight_circuit": flights,
        "gpb_north_south": gpb["comparison"]["points"][0],
        "gpb_west_east": gpb["material_transport"]["west_east"],
        "microscope": free_fall(),
    }
    (out / "calculations.json").write_text(
        json.dumps(results, indent=2, default=str, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    reproduce(parser.parse_args().out)
