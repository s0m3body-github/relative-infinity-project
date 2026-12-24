"""Finite-momentum response of two equal-size hydrogen targets at the Williams settings."""

import csv
from math import hypot, radians, sin, sqrt
from pathlib import Path
import sys
import numpy as np
from quantum.electron_current.collision_light import (
    generate,
    radial,
    readout,
    scattering,
)
from quantum.electron_current.collision_light.response import projection
from quantum.electron_current.collision_light.response.angular_exchange import primary
from quantum.electron_current.collision_light.response.distorted_return import (
    band_phase,
)
from quantum.electron_current.collision_light.response.material_channels.capture import (
    pair,
)
from quantum.electron_current.collision_light.response.spectral_target import solve
from .parallel_reductions import parents
from .science import evidence, verdict

ENERGY = 54.4
BASE = (10, 9, 8, 7)
COUNTS = {"radial": (13, 12, 11, 10), "angular": (*BASE, 6, 6)}
WAVES = ("hydrogen-response-inner", "hydrogen-response-outer")


def kick(angle):
    ki = sqrt(2 * ENERGY / readout.HARTREE_EV)
    kf = sqrt(ki * ki - 0.75)
    return hypot(ki - kf, 2 * sqrt(ki * kf) * sin(radians(angle) / 2))


def sectors(block):
    if not 0 <= block < 43:
        raise ValueError("Block must cover J in 0 through 112")
    if block < 33:
        return range(block, block + 1)
    first = 33 + 8 * (block - 33)
    return range(first, first + 8)


def settings(counts):
    cfg = solve.configuration(34, 40, Path("."))
    cfg.counts = counts
    return cfg


def impulses():
    from flint import arb, ctx
    from quantum.electron_current.collision_light.response.angular_return import tails

    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        (
            "target",
            "radial_step_bohr",
            "angle_deg",
            "q_au",
            "retained_probability",
            "omitted_above_target_l",
            "l_for_0p001_angular_tail",
        )
    )
    for name, counts in [
        ("primary34", BASE),
        ("control36", (13, 12, 11)),
        *COUNTS.items(),
    ]:
        cfg = settings(counts)
        for step in (2, 1):
            grid = radial.mesh(cfg.radius, step, cfg.order)
            atom = radial.target(
                grid, counts, cfg.inner, cfg.scale, bound_shell=3, bound_radius=40
            )
            with ctx.workprec(256):
                ki = (2 * arb(str(ENERGY)) / arb(str(readout.HARTREE_EV))).sqrt()
                kf = (ki**2 - arb(3) / 4).sqrt()
                for angle in (20, 80, 100):
                    q2 = (ki - kf) ** 2 + 4 * ki * kf * (
                        arb(angle) * arb.pi() / 360
                    ).sin() ** 2
                    omitted = tails(q2, 24)
                    limit = next(i for i, t in enumerate(omitted) if t < arb(1) / 1000)
                    measured = sum(
                        projection.populations(grid, atom, kick(angle)).values()
                    )
                    writer.writerow(
                        [
                            name,
                            step,
                            angle,
                            float(q2.sqrt()),
                            measured,
                            float(omitted[len(counts) - 1]),
                            limit,
                        ]
                    )


def outgoing(raw, atom, visible, total_energy):
    # The solver omits the incident identity from S and flux-normalizes open columns.
    amplitude = raw["S"]
    waves = amplitude.copy()
    waves[:, 0] += 1
    flux = abs(np.sum(abs(waves) ** 2, axis=1) - 1)
    if not np.all(np.isfinite(flux)) or max(flux) > 2e-6:
        raise ArithmeticError(f"Unbalanced singlet or triplet flux {flux}")
    columns, opened = [], []
    for c, (a, ell) in enumerate(raw["channels"]):
        if atom[a].energy >= total_energy:
            continue
        opened.append([a, ell, *(pair(z) for z in waves[:, c])])
        if a in visible:
            columns.append(
                [
                    visible.index(a),
                    ell,
                    *(pair(z) for z in amplitude[:, c]),
                    float(raw["born"][c].imag),
                ]
            )
    return dict(
        columns=columns,
        open=opened,
        flux_defect=flux.tolist(),
        iterations=raw["iterations"],
    )


def run(model, block, energy=ENERGY):
    cfg = settings(COUNTS[model])
    generate.initialize(cfg)
    total_energy = generate.TARGET[0].energy + energy / readout.HARTREE_EV
    for j in sectors(block):
        raw = scattering.partial(
            generate.GRID,
            generate.TARGET,
            energy,
            j,
            poisson=generate.GREEN,
            exchange=j <= cfg.exchange_through,
            direct_exchange=j <= cfg.direct_through,
            factorize=generate.FACTORIZE,
        )
        data = outgoing(raw, generate.TARGET, generate.LOW, total_energy)
        evidence(
            f"sector-{j}", dict(J=j, energy_eV=energy, methods=raw["methods"], **data)
        )
    if block == 0:
        evidence("target", generate.low_target(max(cfg.inner, cfg.bound_radius)))
    verdict("diagnostic")


def collision_packet(model, inputs=None, energy=ENERGY):
    packets, hashes = parents(WAVES) if inputs is None else inputs
    blocks = set()
    partials = {}
    atom = None
    worst_flux = 0.0
    for params, files in packets:
        b = params["block"]
        if params["model"] != model or b in blocks:
            raise ValueError("Mixed or repeated atomic target")
        blocks.add(b)
        for j in sectors(b):
            d = files[f"sector-{j}.json"]
            if d["J"] != j or d["energy_eV"] != energy:
                raise ValueError("Mismatched scattering wave")
            partials[str(j)] = {"columns": d["columns"]}
            worst_flux = max(worst_flux, *d["flux_defect"])
        if b == 0:
            atom = files["target.json"]
    if blocks != set(range(43)) or atom is None or len(partials) != 113:
        raise ValueError("Incomplete detector")
    packet = dict(settings={"lmax": 112}, target=atom, partials={str(energy): partials})
    return packet, worst_flux, hashes


def detector(model):
    packet, worst_flux, hashes = collision_packet(model)
    obs = [r for key in ("summed", "orbitals", "photon") for r in primary.points(key)]
    ratios = band_phase.ratio_rows()
    angles = sorted({r.angle for r in obs} | ratios.keys())
    values = {a: readout.intensities(packet, ENERGY, a) for a in angles}

    def compare(observed, width, reference, value):
        return dict(
            observed=observed,
            printed_width=width,
            standard=reference,
            prediction=value,
            signed_residual=value - observed,
            standard_residual=reference - observed,
            inside=abs(value - observed) <= width,
            reference_inside=abs(reference - observed) <= width,
        )

    panel = [
        dict(
            angle=r.angle,
            channel=r.label,
            **compare(r.observed, r.two_sd, r.reference, values[r.angle][r.channel]),
        )
        for r in obs
    ]
    orbital = {
        a: compare(*record, values[a]["two_s"] / values[a]["two_p"])
        for a, record in ratios.items()
    }
    key = [
        next(r for r in panel if r["angle"] == 100 and r["channel"] == "summed"),
        orbital[100],
        next(r for r in panel if r["angle"] == 20 and r["channel"] == "2s method 2"),
    ]
    evidence(
        "detector",
        dict(
            target=COUNTS[model],
            model=model,
            energy_eV=ENERGY,
            maximum_flux_defect=worst_flux,
            joint_three=all(r["inside"] for r in key),
            key_readings=key,
            angular_panel=panel,
            s_over_p=orbital,
            inputs=hashes,
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    task, *args = sys.argv[1:]
    if task == "impulse":
        impulses()
    elif task == "sector":
        run(args[0], int(args[1]), float(args[2]) if len(args) == 3 else ENERGY)
    elif task == "detector":
        detector(args[0])
