"""Certify all nonconstant Fourier sectors on the specified finite periodic boxes."""

import argparse
import csv
import json
from fractions import Fraction
from pathlib import Path

from flint import fmpq

from .exact import (
    analyse_mode,
    no_invariant_subspace,
    orbits,
    rigidity,
    stencil,
    unit_test,
)

HERE = Path(__file__).resolve().parent


def save(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def certify_grid(out, grid=8):
    out.mkdir(exist_ok=True, parents=True)
    fixed = {
        "rigidity": rigidity(),
        "old_update": [no_invariant_subspace(t) for t in (1, -1)],
    }
    witnesses = []
    rows = []
    for scale in (Fraction(1), Fraction(1, 2)):
        for tilt in (1, -1):
            coefficients = stencil(tilt, scale)
            passed = 0
            for indices, multiplicity in orbits(grid):
                Q = analyse_mode(coefficients, tilt, scale, grid, indices)
                test = unit_test(Q)
                rows.append(
                    dict(
                        tilt=tilt,
                        time_scale=str(scale),
                        grid=grid,
                        kx=indices[0],
                        ky=indices[1],
                        kz=indices[2],
                        multiplicity=multiplicity,
                        **test,
                    )
                )
                passed += multiplicity * int(test["power_bounded"])
            print(
                f"Flat spatial cells, tilt {tilt:+d}, time scale {scale}, {passed}/{grid**3 - 1} sectors in fully bounded conjugacy groups.",
                flush=True,
            )
            for flat in (True, False):
                for k in ((0, 0, 4), (0, 4, 4), (0, 0, 2)):
                    Q = analyse_mode(coefficients, tilt, scale, 8, k, flat)
                    polynomial = Q.charpoly()
                    rec = dict(
                        flat=flat,
                        tilt=tilt,
                        time_scale=str(scale),
                        k_on_eight=k,
                        charpoly=[str(c) for c in polynomial.coeffs()],
                        **unit_test(Q),
                    )
                    if flat and scale == 1 and k == (0, 4, 4):
                        lo, hi = (-273, -272) if tilt == 1 else (-222, -221)
                        lo, hi = fmpq(lo, 100), fmpq(hi, 100)
                        assert polynomial(lo) * polynomial(hi) < 0
                        rec["real_root_bracket"] = [str(lo), str(hi)]
                    witnesses.append(rec)
    fixed["witnesses"] = witnesses
    save(out / "finite_grid.csv", rows)
    (out / "certificates.json").write_text(json.dumps(fixed, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "results")
    certify_grid(p.parse_args().out)
