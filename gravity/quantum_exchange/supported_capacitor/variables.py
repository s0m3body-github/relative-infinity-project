"""Finite witnesses for spatial information and relative oscillator phase."""

import argparse
import json
from fractions import Fraction as F
from pathlib import Path


def moments(energy, gaps):
    """Energy, force and force gradient for independently voltage-held patches."""
    values = [
        sum(e / g**n for e, g in zip(energy, gaps, strict=True)) for n in range(3)
    ]
    e, force, m2 = values
    spread = sum(
        ei * ej * (1 / gi - 1 / gj) ** 2
        for i, (ei, gi) in enumerate(zip(energy, gaps))
        for ej, gj in zip(energy[i + 1 :], gaps[i + 1 :])
    )
    assert e * m2 - force**2 == spread
    return {"energy": e, "force": force, "force_gradient": 2 * m2, "spread": spread}


def examples():
    gaps = tuple(map(F, (1, 2, 3)))
    a = moments(tuple(map(F, (1, 5, 1))), gaps)
    b = moments(tuple(map(F, (2, 1, 4))), gaps)
    assert (a["energy"], a["force"]) == (b["energy"], b["force"])
    assert b["force_gradient"] - a["force_gradient"] == F(2, 3)
    oscillator = []
    for flux in (F(1), F(-1)):
        q = F(1)
        q1 = (3 * q + 4 * flux) / 5
        p1 = (-4 * q + 3 * flux) / 5
        assert q1 * q1 + p1 * p1 == 2
        oscillator.append(
            {
                "q": q,
                "flux": flux,
                "total_energy": (q * q + flux * flux) / 2,
                "initial_electric": q * q / 2,
                "terminal_current": flux,
                "later_electric": q1 * q1 / 2,
            }
        )
    assert oscillator[0]["later_electric"] - oscillator[1]["later_electric"] == F(
        24, 25
    )
    return {"spatial_a": a, "spatial_b": b, "oscillator_phase": oscillator}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out", type=Path, default=Path("build/supported-capacitor/variables.json")
    )
    path = parser.parse_args().out
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(json.dumps(examples(), default=str, indent=2) + "\n")
