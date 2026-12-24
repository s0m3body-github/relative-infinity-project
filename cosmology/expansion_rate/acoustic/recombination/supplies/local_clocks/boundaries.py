"""Extract today's field and velocity from the independently calibrated native solves."""

import argparse
import json
from pathlib import Path

from .. import oscillator
from ..fit_oscillator import fit
from ..growth.spectra import ROOT, Solver, columns, controls, spectrum


def extract(native, background, work, out):
    old = json.loads((ROOT / "clock-examples.json").read_text())
    parent = json.loads((ROOT.parent / "oscillator-results.json").read_text())
    names, values, _ = controls("galaxy electron")
    p = dict(zip(names, map(float, values), strict=True))
    cases = [("high", p, parent["1e-29 d=16"]["central"])]
    for label, row in zip(
        ("red positive", "red negative"),
        old["red-giant electron"]["separated_clocks"]["refined"]["pair"],
        strict=True,
    ):
        p = row["inputs"]
        prev = fit((background, work / "drag", p, 1e-29, 16, 1024, 0.16))
        cases.append((label, p, prev))
    engine = Solver(native, work, threads=3)
    result = {}
    for name, p, prev in cases:
        path = spectrum(engine, background, p, 1e-29, 16, prev, refined=True)
        x, v = columns(path.parent / "out_background.dat", ["phi_scf", "phi'_scf"])[
            :, -1
        ]
        result[name] = {
            "x": float(x),
            "velocity_per_year": float(v)
            * 299792458
            / oscillator.MPC_M
            * oscillator.YEAR_S,
            "H0": p["H0"],
            "mass_eV": 1e-29,
            "coupling": 16,
        }
    out.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for n in ("native", "background", "work", "output"):
        p.add_argument(n, type=Path)
    a = p.parse_args()
    extract(a.native, a.background, a.work, a.output)
