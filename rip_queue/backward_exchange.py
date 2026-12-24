"""Reconstruct the backward-angle exchange on each independently staged collision."""

from math import cos, isclose, pi, sin
import sys
import numpy as np
from quantum.electron_current.collision_light import readout
from quantum.electron_current.collision_light.response.distorted_return import (
    backward_exchange as law,
)
from .parallel_reductions import parents
from .science import evidence, verdict
from .spin_energy import ANCHOR, ORIGIN, observations, prepared_packet
from .spin_transfer import detector
from .target_response import WAVES, collision_packet


RATIOS = {"lam", "real", "imag", "s_over_p"}
FROZEN = "a3b29794be384e7b9d0b20841d19f177"
OFF_GRID = -0.713


def load_inputs(model, energy):
    if model in ("34", "36"):
        packets, hashes = parents("hydrogen-phase-energy")
        if len(packets) != 1 or packets[0][0] != {
            "target": model,
            "energy": f"{energy:g}",
        }:
            raise ValueError("Wrong baseline energy or target")
        before = packets[0][1]["spin-energy.json"]
        packet, strength, flux = prepared_packet(int(model), energy)
        if before["origin"] != ORIGIN or strength != before["original_100eV_strength"]:
            raise ValueError("Wrong archived phase or 100 eV normalization")
        rows = [
            dict(
                angle=r["angle"],
                channel=r["channel"],
                panel=r["panel"],
                data=r["data"],
                bars=r["bars"],
                reference=r["reference"],
                original=r["predictions"]["original"],
                frozen=r["predictions"]["constant"],
            )
            for r in before["rows"]
        ]
        return packet, before["parameters"], rows, strength, flux, hashes
    if energy != ANCHOR or model not in ("angular", "radial"):
        raise ValueError("The enlarged atoms have only a 54.4 eV incident calculation")
    packets, hashes = parents(
        (*WAVES, "hydrogen-frozen-target-transfer"),
        revision_group=lambda p: "wave" if "block" in p else "phase",
    )
    if FROZEN not in hashes or len(packets) != 44:
        raise ValueError("Expected the frozen control and all 43 sector bundles")
    ((_, control),) = [(p, v) for p, v in packets if not p]
    saved = control["frozen-transfer.json"]
    wave_hashes = {k: v for k, v in hashes.items() if k != FROZEN}
    packet, flux, _ = collision_packet(
        model, ([(p, v) for p, v in packets if p], wave_hashes)
    )
    panel = {(r["angle"], r["label"]): r for r in saved["targets"][model]["rows"]}
    rows = list(observations(energy))
    for r in rows:
        q = panel[r["angle"], r["panel"]]
        if q["observed"] != r["data"]["observed"] or q["standard"] != r["reference"]:
            raise ValueError("Incompatible enlarged-atom measurement")
        r["frozen"] = q["prediction"]
    return packet, saved["means"], rows, 0.0, flux, hashes


def spin_values(waves):
    return np.array([spin for _, spin in waves])


def build_response(
    packet,
    energy,
    coordinates,
    rows,
    *,
    donors=law.DONORS,
    windows=law.WINDOWS,
    reverse_odd=False,
):
    means = [
        complex(x, y) for x, y in zip(coordinates[::2], coordinates[1::2], strict=True)
    ]
    if len(means) != 4 or any(abs(z) > 1 for z in means):
        raise ValueError("Invalid frozen phase calibration")

    def frozen(waves):
        return detector(waves, means[:2], True, p_phases=means[2:])

    angles = sorted({r["angle"] for r in rows})
    original = {
        a: [readout.amplitudes(packet, energy, a, lmax=j) for j in (4, 16, 112)]
        for a in angles
    }
    scores = {a: (frozen(w), detector(w, [1, 1], True)) for a, w in original.items()}
    for row in rows:
        fixed, coherent = (v[row["channel"]] for v in scores[row["angle"]])
        if not isclose(
            fixed, row["frozen"], rel_tol=1e-10, abs_tol=1e-11
        ) or not isclose(
            coherent, row.get("original", coherent), rel_tol=1e-10, abs_tol=1e-11
        ):
            raise ArithmeticError("Zero encounter fails the archived detector")
        row["original"] = coherent
    families = {}
    worst_flux = worst_replay = 0.0
    for donor in donors:
        for window in windows:
            rotated = []
            for t in (pi, pi / 2, OFF_GRID):
                p, residual = law.rotated_packet(
                    packet, energy, donor, window, t, reverse_odd=reverse_odd
                )
                rotated.append(p)
                worst_flux = max(worst_flux, residual)
            samples = {}
            direct = {}
            for angle, (early, through, full) in original.items():
                backwards, quarter = [
                    spin_values(readout.amplitudes(p, energy, angle, lmax=4))
                    for p in rotated[:2]
                ]
                forward = spin_values(early)
                cosine = (forward - backwards) / 2
                sine = quarter - forward + cosine
                speed = [k for k, _ in full]
                baseline = spin_values(full)
                readings = []
                for t in 2 * pi * np.arange(5) / 5:
                    spins = baseline + (cos(t) - 1) * cosine + sin(t) * sine
                    readings.append(
                        frozen((early, through, list(zip(speed, spins, strict=True))))
                    )
                samples[angle] = readings
                # Directly re-sum every partial wave for an extra, signed coupling.
                explicit = [
                    readout.amplitudes(rotated[2], energy, angle, lmax=j)
                    for j in (4, 16, 112)
                ]
                direct[angle] = frozen(explicit)
            table = []
            for row in rows:
                a, c = row["angle"], row["channel"]
                readings = samples[a]
                den = np.array([v["two_p"] if c in RATIOS else 1.0 for v in readings])
                num = law.harmonics(
                    [v[c] * d for v, d in zip(readings, den, strict=True)]
                )
                denom = (
                    law.harmonics(den) if c in RATIOS else np.array([1.0, 0, 0, 0, 0])
                )
                pred = (law.basis(OFF_GRID) @ num) / (law.basis(OFF_GRID) @ denom)
                err = abs(pred - direct[a][c])
                worst_replay = max(worst_replay, err)
                if not isclose(pred, direct[a][c], rel_tol=1e-10, abs_tol=1e-11):
                    raise ArithmeticError(
                        "Interpolated response differs from the direct detector"
                    )
                table.append([num.tolist(), denom.tolist()])
            families[donor + "/" + window] = table
    return dict(
        rows=rows,
        coefficients=families,
        worst_exchange_flux_defect=worst_flux,
        worst_direct_detector_difference=float(worst_replay),
        check_radians=OFF_GRID,
    )


def run(model, energy, coherent=False):
    packet, means, rows, strength, flux, hashes = load_inputs(model, energy)
    if (
        len(rows) != {16.5: 37, 50: 28, 54: 14, 54.4: 69, 100: 25}[energy]
        or flux > 2e-6
    ):
        raise ValueError("Incomplete measured panel or excessive incoming flux defect")
    if coherent:
        # Replay against the independently stored original counts. For the enlarged
        # target, the coherent detector and its archived frozen-phase comparison
        # are additionally checked by the paired endpoint reduction.
        original = {
            a: readout.intensities(packet, energy, a)
            for a in {r["angle"] for r in rows}
        }
        for r in rows:
            values = original[r["angle"]]
            values["s_over_p"] = values["two_s"] / values["two_p"]
            r["frozen"] = values[r["channel"]]
        means = [1.0, 0.0] * 4
        output = build_response(
            packet,
            energy,
            means,
            rows,
            donors=("ground", "singlet-ground"),
            windows=("J0-1",),
        )
    else:
        output = build_response(packet, energy, means, rows)
    evidence(
        "backward-exchange",
        dict(
            model=model,
            energy=energy,
            means=means,
            inputs=hashes,
            incoming_flux_defect=flux,
            original_strength=strength,
            **output,
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run(sys.argv[1], float(sys.argv[2]), sys.argv[3:] == ["coherent"])
