"""Generate bounded apparatus readings; use the simulator for the measured phases."""

import argparse
import json
from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path

from .material import (
    GAMMA_T,
    OMEGA_T,
    half_cycle,
    refinement_bound,
    release,
    shape_change,
    surface_exchange,
)


def display_interval(center, width=0):
    scale = 10**8
    low = (scale * (center - width)) // 1
    high = -((-scale * (center + width)) // 1)

    def decimal(i):
        sign = "-" if i < 0 else ""
        return f"{sign}{abs(i) // scale}.{abs(i) % scale:08d}"

    return [decimal(low), decimal(high)]


def study():
    records = {}
    for n in (16, 32, 64, 128):
        mesh = {}
        for name, r in (("prompt", 1), ("stored", Q(-3, 5))):
            run = release(n, r)
            assert run["phase_from_source"] == run["phase_from_light"]
            assert run["emitted_fraction"] + run["remaining_fraction"] == 1
            phases = run["phase_from_light"]
            bounds = refinement_bound(n, r)
            mesh[name] = {
                "finite_gates": [display_interval(v) for v in phases],
                "continuous_gates": [
                    display_interval(v, b) for v, b in zip(phases, bounds)
                ],
                "twice_each_bound_for_any_finer_mesh": [
                    display_interval(2 * b) for b in bounds
                ],
                "finite_radiated_energy_fraction": display_interval(
                    run["emitted_fraction"]
                ),
                "finite_stored_port_energy_fraction": display_interval(
                    run["stored_in_port"]
                ),
                "energy_and_momentum_closed": run["net_normal_impulse"] == 0
                and run["opposite_flux_sum"] == run["emitted_fraction"],
            }
        records[n] = mesh
    witnesses = [Q(1, 1024) + 4 * Q(j, 63) for j in range(9)]
    last = witnesses[-1]
    witnesses.extend(last + Q(3 * j, 50) for j in range(1, 9))
    pairs = [half_cycle(a) for a in witnesses]
    gap = min(max(abs(x - y) for x, y in zip(p, q)) for p, q in pairwise(pairs))
    assert gap > Q(1, 32)
    return {
        "omega_T": str(OMEGA_T),
        "gamma_T": str(GAMMA_T),
        "meshes": records,
        "old_switch_displacement_and_rate": shape_change([(1, 1), (1, -1)]),
        "one_sided_incoming_example": surface_exchange(1, 0, Q(1, 2)),
        "ratios_excluding_four_bits": list(map(str, witnesses)),
        "minimum_two_record_spacing": str(gap),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    text = json.dumps(study(), indent=2, default=str) + "\n"
    if a.out:
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(text)
    else:
        print(text, end="")
