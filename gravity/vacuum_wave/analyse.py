"""Reproduce the vacuum-patch solves, held-out loops and stability audits."""

import argparse
import csv
import json
from fractions import Fraction
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import itertools

import matplotlib.pyplot as plt
import numpy as np

from .certificate import certify
from .evolution import march
from .mesh import DG, PAIRS, Patch, assemble, simplex_balance
from .modes import incoming, quotient
from .transport import ARMS, BASE, DURATION, benchmark, record

HERE = Path(__file__).resolve().parent
RESOLUTIONS = (8, 12, 16, 24, 32, 48, 64, 96, 128, 256)


def save(out, name, rows):
    with (out / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def audit(slab, strips):
    cross = max(np.max(abs(slab[7:15] @ x)) for x in strips)
    glue = max(np.max(abs(p[15:] - q[:7])) for p, q in itertools.pairwise(strips))
    spatial = max(
        np.max(abs(slab[15:] @ p + slab[:7] @ q)) for p, q in itertools.pairwise(strips)
    )
    return float(cross), float(spatial), float(glue)


def controls():
    boost = np.array(
        [[5 / 4, 3 / 4, 0, 0], [3 / 4, 5 / 4, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    )
    patch = Patch(-1)
    changed = Patch(-1, frame=boost)
    controls = []
    for pol in ("plus", "cross"):
        n = 16
        strips, _ = march(patch, n, pol, 11)
        shifted, _ = march(patch, n, pol, 11, gauge=True)
        boosted, _ = march(changed, n, pol, 11)
        for i, arm in enumerate(ARMS, 1):
            ref = record(patch, strips, n, arm)[0]
            gauge_error = np.max(abs(record(patch, shifted, n, arm)[0] - ref))
            boost_error = np.max(abs(record(changed, boosted, n, arm)[0] - ref))
            eps = 1e-5
            hi = record(patch, strips, n, arm, finite_amplitude=eps)[0]
            lo = record(patch, strips, n, arm, finite_amplitude=-eps)[0]
            transport_error = np.max(abs((hi - lo) / (2 * eps) - ref.real))
            assert max(gauge_error, boost_error) < 1e-9 and transport_error < 1e-8
            controls.append(
                {
                    "polarization": pol,
                    "arm": i,
                    "gauge": gauge_error,
                    "boost": boost_error,
                    "finite_transport_derivative": transport_error,
                }
            )
    return controls


def sweep():
    rows = []
    for cadence in (Fraction(1, 4), Fraction(1, 3), Fraction(2, 5), Fraction(1, 2)):
        for tilt in (1, -1):
            patch = Patch(tilt, cadence)
            for j in range(1, 33):
                theta = np.pi * j / 32
                _, _, Q = quotient(patch, assemble(patch, theta), theta)
                radius = max(abs(np.linalg.eigvals(Q)))
                rows.append(
                    {
                        "cadence": str(cadence),
                        "tilt": tilt,
                        "phase_over_pi": j / 32,
                        "radius": radius,
                    }
                )
    return rows


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    # Existing four-simplex timelike star at its flat solution, one interior edge.
    q = np.array([-2 if (i, j) == (0, 1) else (2.5 if i < 2 else 8) for i, j in PAIRS])
    block, _ = simplex_balance(np.einsum("k,kij->ij", q, DG))
    star_jacobian = 4 * block[0, 0]
    assert abs(star_jacobian - 7 / (4 * np.sqrt(2))) < 1.0e-12
    records = []
    spectra = []
    solves = []
    for tilt in (1, -1):
        patch = Patch(tilt)
        for n in RESOLUTIONS:
            theta = 2 * np.pi / n
            slab = assemble(patch, theta)
            _T, _Z, Q = quotient(patch, slab, theta)
            for e in sorted(np.linalg.eigvals(Q), key=lambda z: (np.angle(z), abs(z))):
                spectra.append(
                    {
                        "tilt": tilt,
                        "n": n,
                        "real": e.real,
                        "imag": e.imag,
                        "modulus": abs(e),
                        "phase": np.angle(e),
                    }
                )
            last = int(np.ceil((BASE[0] + DURATION) * n / patch.input_basis[0, 0])) + 1
            for pol in ("plus", "cross"):
                methods = ["past_slab"] if tilt < 0 else ["incoming_modes"]
                if tilt > 0 and n <= 32:
                    methods.append("past_slab")
                for method in methods:
                    projection = None
                    if method == "past_slab":
                        strips, info = march(patch, n, pol, last)
                        projection = info["initial_projection"]
                        radius = max(abs(np.linalg.eigvals(Q)))
                    else:
                        strips, _lam, ev, _cond = incoming(
                            patch, slab, theta, pol, last
                        )
                        radius = max(abs(ev))
                    cross, spatial, glue = audit(slab, strips)
                    magnitude = max(np.max(abs(x)) for x in strips)
                    assert max(cross, spatial, glue) < 1e-8 * max(1, magnitude)
                    solves.append(
                        {
                            "tilt": tilt,
                            "n": n,
                            "polarization": pol,
                            "method": method,
                            "initial_projection": projection,
                            "max_state": magnitude,
                            "crossing_residual": cross,
                            "spatial_residual": spatial,
                            "common_slice_error": glue,
                            "quotient_radius": radius,
                        }
                    )
                    for i, arm in enumerate(ARMS, 1):
                        actual, jump = record(patch, strips, n, arm)
                        ref = benchmark(arm, pol)
                        error = np.linalg.norm(actual - ref) / np.linalg.norm(ref)
                        rows = {
                            "tilt": tilt,
                            "n": n,
                            "polarization": pol,
                            "method": method,
                            "arm": i,
                            "x_real": actual[0].real,
                            "x_imag": actual[0].imag,
                            "y_real": actual[1].real,
                            "y_imag": actual[1].imag,
                            "ref_x_real": ref[0].real,
                            "ref_x_imag": ref[0].imag,
                            "ref_y_real": ref[1].real,
                            "ref_y_imag": ref[1].imag,
                            "relative_error": error,
                            "face_compatibility_error": jump,
                        }
                        records.append(rows)
    scans = sweep()
    save(out, "loops.csv", records)
    save(out, "evolution.csv", solves)
    save(out, "modes.csv", spectra)
    save(out, "stability_scan.csv", scans)
    save(out, "controls.csv", controls())
    certs = [certify(tilt) for tilt in (1, -1)]
    (out / "certificates.json").write_text(json.dumps(certs, indent=2) + "\n")
    plot(out, records, scans)
    return records


def plot(out, records, scans):
    fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.6), layout="constrained")
    for tilt, method, label, color in [
        (-1, "past_slab", "Negative tilt, full march", "#08746e"),
        (1, "past_slab", "Positive tilt, full march", "#ad5035"),
        (1, "incoming_modes", "Positive tilt, two modes", "#566698"),
    ]:
        picked = [r for r in records if r["tilt"] == tilt and r["method"] == method]
        ns = sorted({r["n"] for r in picked})
        errs = [max(r["relative_error"] for r in picked if r["n"] == n) for n in ns]
        a.loglog(ns, errs, ".-", label=label, color=color)
    a.set(
        xlabel="Cells per wavelength",
        ylabel="Largest relative loop error",
        title="Two arms and two polarizations",
    )
    a.legend(fontsize=8, frameon=False)
    for tilt, color in [(-1, "#08746e"), (1, "#ad5035")]:
        sel = [r for r in scans if r["cadence"] == "1/2" and r["tilt"] == tilt]
        b.plot(
            [r["phase_over_pi"] for r in sel],
            [r["radius"] for r in sel],
            color=color,
            label="Negative tilt" if tilt < 0 else "Positive tilt",
        )
    b.axhline(1, color="gray", linestyle=":", linewidth=1)
    b.set(
        xlabel="Longitudinal phase per cell / π",
        ylabel="Largest modulus per step",
        title="After removing coordinate freedom",
        ylim=(0.94, 2.4),
    )
    b.legend(fontsize=8, frameon=False)
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(out / "refinement.svg")
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "results")
    run(p.parse_args().out)
