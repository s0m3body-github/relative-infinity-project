"""Blind absolute hydrogen excitation curves at two energies measured by two laboratories."""

import json
from pathlib import Path
import sys
import numpy as np

from quantum.electron_current.collision_light import generate, readout
from quantum.electron_current.collision_light.response.distorted_return import (
    backward_exchange,
    model,
)
from quantum.electron_current.collision_light.response.material_channels import capture
from quantum.electron_current.collision_light.response.separated_pair import material
from quantum.electron_current.collision_light.response.spectral_target import (
    reduce,
    solve,
)
from .encounter_fractions import DONORS
from .parallel_reductions import parents
from .science import evidence, verdict
from .spin_energy import ORIGIN
from .spin_transfer import detector

SECTORS = ("hydrogen-forecast-inner", "hydrogen-forecast-outer")
ROOT = Path("build/encounter-forecast")


def waves(block):
    if 0 <= block < 5:
        return range(block, block + 1)
    if 5 <= block < 12:
        first = 5 + 4 * (block - 5)
        return range(first, first + 4)
    if 12 <= block < 17:
        first = 33 + 16 * (block - 12)
        return range(first, first + 16)
    raise ValueError("Unknown partial-wave block")


def raw(atom, energy, block):
    folder = ROOT / f"n{atom}-r40"
    folder.mkdir(parents=True, exist_ok=True)
    generate.initialize(solve.configuration(atom, 40, folder))
    data = {}
    for j in waves(block):
        capture.sector((atom, energy, j, folder), compare_old=False)
        data[j] = json.loads((folder / f"{energy}-{j}.json").read_bytes())
    evidence(
        "forecast-waves", dict(atom=atom, energy=energy, block=block, partials=data)
    )
    verdict("diagnostic")


def curves(packet, energy, panel, coords, angles, second_contact=None):
    means = [complex(x, y) for x, y in zip(coords[::2], coords[1::2], strict=True)]
    names = ("two_s", "two_p", "excitation")

    def counts(p, angle):
        amps = [readout.amplitudes(p, energy, angle, lmax=j) for j in (4, 16, 112)]
        bare = detector(amps, [1.0, 1.0], True)
        marked = detector(amps, means[:2], True, p_phases=means[2:])
        return np.array([[r[k] for k in names] for r in (bare, marked)])

    base = np.array([counts(packet, a)[0] for a in angles])
    result = {}
    for donor in ("singlet-ground",) if second_contact else DONORS:
        info = panel["donors"][donor]
        w = info["mark_probability"]
        prepared = [
            backward_exchange.rotated_packet(
                packet,
                energy,
                donor,
                "J0-1",
                direction * np.deg2rad(info["degrees"]),
                reverse_odd=True,
            )[0]
            for direction in (-1, 1)
        ]
        if second_contact:
            channel, angle = second_contact
            prepared = [
                backward_exchange.rotated_packet(
                    p,
                    energy,
                    channel,
                    "J2-4",
                    sign * np.deg2rad(angle),
                    reverse_odd=True,
                )[0]
                for sign, p in zip((-1, 1), prepared, strict=True)
            ]
        active = []
        for a in angles:
            average = (counts(prepared[0], a) + counts(prepared[1], a)) / 2
            active.append((1 - w) * average[0] + w * average[1])
        values = np.asarray(active)
        for table in (base, values):
            if np.min(table) < -1e-14 or not np.allclose(
                table[:, 0] + table[:, 1], table[:, 2], rtol=1e-13, atol=1e-14
            ):
                raise ArithmeticError("Inconsistent absolute orbital count")
        result[donor] = values.tolist()
    return dict(
        angles=angles,
        columns=list(names),
        units="a0^2/sr",
        bare=base.tolist(),
        active=result,
    )


def sphere_integral(density, order):
    """Integrate absolute orbital counts over the azimuth and the full polar sphere."""
    u, weights = np.polynomial.legendre.leggauss(order)
    counts = density(np.degrees(np.arccos(u)).tolist())
    return {
        k: (2 * np.pi * weights @ np.asarray(v)).tolist()
        for k, v in {"bare": counts["bare"], **counts["active"]}.items()
    }


def reconstruct(atom, energy, packets, *, raw=False):
    folder = ROOT / f"n{atom}-r40"
    folder.mkdir(parents=True, exist_ok=True)
    seen = set()
    for p, files in packets:
        if "block" not in p:
            continue
        d = files["forecast-waves.json"]
        b = p["block"]
        if (
            (p["atom"], float(p["energy"])) != (str(atom), energy)
            or (d["atom"], d["energy"], d["block"]) != (atom, energy, b)
            or set(map(int, d["partials"])) != set(waves(b))
            or b in seen
        ):
            raise ValueError("Inconsistent forecast wave input")
        seen.add(b)
        for j, row in d["partials"].items():
            generate.save_json(folder / f"{energy}-{j}.json", row)
    if seen != set(range(17)):
        raise ValueError("Need all open channels and J = 0 through 112")
    cfg, direct, data = reduce.load(atom, 40, energy, ROOT)
    if raw:
        blocks, flux = reduce.outgoing(data, direct, "raw", 0)
        if flux > 2e-6:
            raise ArithmeticError("Unbalanced raw incident wave")
        return reduce.low_columns(data, direct, cfg, blocks), 0.0, flux
    field = model.FIELDS["channel"]
    strength = model.load_fit(field)["primary"]["strength"]
    sectors = field.sectors(atom, direct, data)
    blocks, flux = material.outgoing(sectors, direct, strength, model.SCALE)
    packet = reduce.low_columns(data, direct, cfg, blocks)
    return packet, strength, flux


def eighth_readout(bare, dipole, singlet, g):
    return (1 - g) * bare + g * (7 * dipole + singlet) / 8


def predict(atom, energy, replay=False, integral=False):
    recipes = ("hydrogen-encounter-fractions", "hydrogen-paired-phases")
    packets, hashes = parents(
        recipes if replay else (*recipes, *SECTORS),
        revision_group=lambda p: (
            "wave" if "block" in p else "phase" if "group" in p else "fractions"
        ),
    )
    if ORIGIN not in hashes or "d5cb1bc00fbe433a8fbd6223e6d3e335" not in hashes:
        raise ValueError(
            "Expected the frozen phase fit and matched encounter endpoints"
        )
    look = {
        k: v
        for _, files in packets
        for k, v in files.items()
        if k != "forecast-waves.json"
    }
    coords = look["joint-orbital-phases.json"]["results"]["with_protected"]["separate"][
        "point"
    ]
    anchor = look["encounter-fractions.json"]["panels"][f"{atom}@50"]
    if replay:
        from .spin_energy import prepared_packet

        packet, strength, flux = prepared_packet(atom, energy)
        angles = [r["angle"] for r in anchor["rows"]]
    else:
        packet, strength, flux = reconstruct(atom, energy, packets)
        angles = list(range(5, 161))
    if len(coords) != 8 or flux > 2e-6:
        raise ArithmeticError("Incomplete spin data or flux imbalance")
    if integral:
        values = {
            str(n): sphere_integral(
                lambda angles: curves(packet, energy, anchor, coords, angles), n
            )
            for n in (128, 256)
        }
        evidence(
            "integrated-excitation",
            dict(
                inputs=hashes,
                atom=atom,
                energy=energy,
                flux_defect=flux,
                units="a0^2",
                columns=["two_s", "two_p", "excitation"],
                values=values,
            ),
        )
        verdict("diagnostic")
        return
    out = curves(packet, energy, anchor, coords, angles)
    difference = None
    if replay:
        errors = []
        for donor in DONORS:
            n0, d0, n1, d1 = np.asarray(anchor["donors"][donor]["pair"]).T
            for y, forecast in (
                (n0 / d0, out["bare"]),
                (n1 / d1, out["active"][donor]),
            ):
                errors.extend(abs(y - np.asarray(forecast)[:, 2]))
        difference = float(max(errors))
        if difference > 1e-9:
            raise ArithmeticError(
                f"50 eV absolute detector control failed: {difference:g}"
            )
    evidence(
        "forecast-curves",
        dict(
            inputs=hashes,
            atom=atom,
            energy=energy,
            flux_defect=flux,
            normalization_100=strength,
            replay_error=difference,
            **out,
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    action, atom, energy = sys.argv[1:4]
    if action == "sector":
        raw(int(atom), float(energy), int(sys.argv[4]))
    else:
        predict(int(atom), float(energy), action == "replay", action == "integral")
