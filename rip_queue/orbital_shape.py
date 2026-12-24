"""Reconstruct the Williams orbital-ratio angular shape before any added encounter."""

import json

from quantum.electron_current.collision_light import readout
from quantum.electron_current.collision_light.response.distorted_return import (
    band_phase,
    model,
)
from quantum.electron_current.collision_light.response.spectral_target import reduce

from .extended_beam_audit import REGISTER, bundle, hex_packet


def orbital_ratios(packet, angles, cutoff):
    result = {}
    for angle in angles:
        counts = readout.intensities(packet, 54.4, angle, lmax=cutoff, topup=True)
        if min(counts["two_s"], counts["two_p"]) <= 0:
            raise ValueError("Both detected populations must be positive")
        result[angle] = counts["two_s"] / counts["two_p"]
    return result


def raw_target(n, energy=54.4, source=None):
    if source is None:
        source = model.FIELDS["channel"].source(n, energy)
    cfg, direct, data = reduce.load(n, 40, energy, source)
    blocks, defect = reduce.outgoing(data, direct, "raw", 0)
    if defect > 2e-6:
        raise ArithmeticError("Raw flux defect exceeds the historical tolerance")
    return reduce.low_columns(data, direct, cfg, blocks)


def hex_receipts():
    ids = {}
    groups = json.loads((REGISTER / "parallel-brain-runs.json").read_bytes())["groups"]
    for group in groups:
        if group["recipe"] == "hex-incident":
            for run, grid, j in group["rows"]:
                ids[f"hex-{grid}-54.4-{j}"] = run
    offline = json.loads((REGISTER / "offline-brain-runs.json").read_bytes())["runs"]
    for run in offline:
        if run["recipe"] == "hex-incident":
            p = run["parameters"]
            ids[f"hex-{p['grid']}-54.4-{p['j']}"] = run["id"]
    return ids


def replay():
    measured = band_phase.ratio_rows()
    near, far = 30, 90
    near_value, near_width, _ = measured[near]
    far_value, far_width, _ = measured[far]
    observed = {
        "central": far_value / near_value,
        "outer_rectangle": [
            (far_value - far_width) / (near_value + near_width),
            (far_value + far_width) / (near_value - near_width),
        ],
    }

    def score(ratios):
        rows = {}
        for angle, (value, width, reference) in measured.items():
            r = ratios[angle]
            rows[angle] = {
                "ratio": r,
                "residual": r - value,
                "reference": reference,
                "reference_residual": reference - value,
                "measured": value,
                "printed_width": width,
                "gain_interval": [(value - width) / r, (value + width) / r],
            }
        forward = [
            row["gain_interval"]
            for angle, row in rows.items()
            if angle <= 70 and abs(row["reference_residual"]) <= row["printed_width"]
        ]
        return {
            "shape": ratios[far] / ratios[near],
            "forward_gain_lower": max(low for low, _ in forward),
            "forward_gain_upper": min(high for _, high in forward),
            "rows": rows,
        }

    scores = {"Kingston": score({a: ref for a, (_, _, ref) in measured.items()})}
    template = raw_target(34)
    scores["34"] = score(orbital_ratios(template, measured, 112))
    scores["36"] = score(orbital_ratios(raw_target(36), measured, 112))
    for grid, job in (
        ("angular", "f21cec25f20542739ad674aad9c1246d"),
        ("radial", "ecce12e8290d431a96ae4cfd9ab51949"),
    ):
        record = bundle(job)[1]["detector.json"]
        if record["model"] != grid or record["energy_eV"] != 54.4:
            raise ValueError("Incorrect enlarged target receipt")
        scores[grid] = score(
            {int(a): r["prediction"] for a, r in record["s_over_p"].items()}
        )
    ids = hex_receipts()
    for grid in ("base", "radial", "angular", "joint"):
        cuts = (16, 24, 32) if grid in ("base", "radial") else (16, 24)
        hex_waves = hex_packet(template, 54.4, grid, ids, max(cuts))
        for j in cuts:
            scores[f"Hex {grid} J={j}"] = score(orbital_ratios(hex_waves, measured, j))
    return {
        "near_angle": near,
        "far_angle": far,
        "observed": observed,
        "scores": scores,
    }


if __name__ == "__main__":
    print(json.dumps(replay(), allow_nan=False, indent=2))
