"""Score the four completed enlarged-target beams and the independent Hex cutoffs."""

import json
from copy import deepcopy
from math import sqrt
from pathlib import Path
import tempfile

import numpy as np
from quantum.electron_current.collision_light import readout
from quantum.electron_current.collision_light.response.distorted_return import (
    backward_exchange,
    grafe30,
)
from quantum.electron_current.collision_light.response.spectral_target import reduce
from .backward_comparison import intervals
from .data import sha
from .encounter_eighth import CALIBRATION, GATE, ORIGIN, branch_endpoints
from .encounter_forecast import eighth_readout, waves
from .encounter_grafe import grade
from .parallel_reductions import incident_waves, replace_incident
from .target_response import collision_packet

RESULTS = Path("build/brain-compute/results")
REGISTER = Path("repo/continuity")


def bundle(job, digest=None):
    path = RESULTS / (job + ".json")
    if digest and sha(path) != digest:
        raise ValueError(f"Evidence hash mismatch for {job}")
    row = json.loads(path.read_bytes())
    if row["run"]["id"] != job or row["run"]["status"] != "completed":
        raise ValueError(f"Invalid evidence for {job}")
    return row["run"]["parameters"], {k: v["data"] for k, v in row["files"].items()}


def native_packet(model, energy, forecast, expected, work):
    folder = work / f"n{model}-r40"
    folder.mkdir(exist_ok=True)
    for block in range(17):
        run = forecast[f"{model}-{energy:g}-{block}"]
        _, files = bundle(run["id"], expected[run["id"]])
        data = files["forecast-waves.json"]
        if (data["atom"], data["energy"], data["block"]) != (model, energy, block):
            raise ValueError("Wrong incoming beam")
        for j in waves(block):
            (folder / f"{energy}-{j}.json").write_text(
                json.dumps(data["partials"][str(j)])
            )
    cfg, direct, data = reduce.load(model, 40, energy, work)
    blocks, defect = reduce.outgoing(data, direct, "raw", 0)
    if defect > 2e-6:
        raise ArithmeticError("Raw beam fails flux check")
    return reduce.low_columns(data, direct, cfg, blocks)


def frozen_counts(packet, energy, rows, anchor, coords, fraction):
    if any(r["channel"] != "excitation" for r in rows):
        raise ValueError("This audit scores absolute summed excitation")
    angles = [r["angle"] for r in rows]
    paths = branch_endpoints(packet, energy, anchor, coords, angles)
    raw = np.array(paths["bare"])
    frozen = eighth_readout(
        raw,
        np.array(paths["active"]["dipole"]),
        np.array(paths["active"]["singlet"]),
        fraction,
    )
    lo, hi = intervals(rows)
    out = {}
    for name, a in (("before_encounter", raw), ("frozen", frozen)):
        out[name] = dict(
            angles=angles,
            orbitals=a.tolist(),
            passes=int(((lo <= a[:, 2]) & (a[:, 2] <= hi)).sum()),
        )
        if energy == 30:
            out[name]["measurement"] = grade(a[:, 2].tolist(), grafe30.readings())
    return out


def hex_packet(packet, energy, grid, ids, cutoff):
    # Keep the same hydrogen bound-state form factors and Born coefficients when
    # switching grids. replace_incident returns S; the detector reads S minus I.
    packets = [
        bundle(ids[f"hex-{grid}-{energy:g}-{j}"]) for j in range(cutoff + 1)
    ]
    for j, (params, files) in enumerate(packets):
        r = files["hex-incident.json"]
        if (params["grid"], r["grid"], r["energy_eV"], r["J"]) != (
            grid,
            grid,
            energy,
            j,
        ):
            raise ValueError("Mismatched Hex amplitudes")
    h, sign = incident_waves(packets, grid, cutoff)
    p = deepcopy(packet)
    t = p["target"]
    blocks = p["partials"][str(energy)]
    columns = {j: {"open": r["columns"]} for j, r in blocks.items()}
    replace_incident(
        columns,
        [0, 1, 2],
        t["energies"],
        sqrt(2 * energy / readout.HARTREE_EV),
        h,
        range(cutoff + 1),
        sign,
    )
    for j in h:
        for c in blocks[str(j)]["columns"]:
            if c[0] == 0:
                for spin in (2, 3):
                    c[spin][0] -= 1
    return p


def hex_panel(packet, energy, grid, ids, cutoffs):
    p = hex_packet(packet, energy, grid, ids, max(cutoffs))
    angles = [r["angle_deg"] for r in grafe30.readings()]
    result = {}
    for j in cutoffs:
        modes = {}
        for topup in (False, True):
            y = [
                readout.intensities(p, energy, a, lmax=j, topup=topup)["excitation"]
                for a in angles
            ]
            modes["born_tail" if topup else "truncated"] = dict(
                angles=angles, excitation=y
            )
            if energy == 30:
                modes["born_tail" if topup else "truncated"]["score"] = grade(
                    y, grafe30.readings()
                )
        result[j] = modes
    return result


def audit():
    groups = json.loads((REGISTER / "suspension-experiments.json").read_bytes())[
        "groups"
    ]
    forecast = json.loads((REGISTER / "hydrogen-encounter-runs.json").read_bytes())[
        "groups"
    ]["forecast"]
    panels = bundle(CALIBRATION)[1]["encounter-fractions.json"]["panels"]
    coords = bundle(ORIGIN)[1]["joint-orbital-phases.json"]["results"][
        "with_protected"
    ]["separate"]["point"]
    (gate,) = [
        t
        for t in bundle(GATE)[1]["encounter-threshold.json"]["trials"]
        if t["protected"] == [246, 246]
        and t["radius"] == 1.5
        and t["sign"] == -1
        and t["donor"] == "singlet-ground"
    ]
    targets = {}
    hex_results = {}
    with tempfile.TemporaryDirectory(dir="build") as tmp:
        for energy in (30.0, 50.0, 40.0):
            models = {
                30.0: ("34", "36", "radial", "angular"),
                50.0: ("radial", "angular"),
                40.0: ("34",),
            }[energy]
            for model in models:
                id = groups["surfaces"]["jobs"][f"surface-phase-{model}-{energy:g}"]
                scored = bundle(id)[1]["surface-counts.json"]
                if (scored["energy"], scored["model"]) != (energy, model):
                    raise ValueError("Wrong detector")
                if model in ("34", "36"):
                    packet = native_packet(
                        int(model), energy, forecast, scored["inputs"], Path(tmp)
                    )
                else:
                    ids = [
                        groups["waves-cosmos"]["jobs"][
                            f"extended-{model}-{energy:g}-{b}"
                        ]
                        for b in range(43)
                    ]
                    packet, defect, _ = collision_packet(
                        model,
                        ([bundle(i, scored["inputs"][i]) for i in ids], {}),
                        energy,
                    )
                    if defect > 2e-6:
                        raise ArithmeticError("Enlarged beam fails flux check")
                if model == "34":
                    for grid, stops in (
                        ("base", (8, 12, 16, 20, 24)),
                        ("angular", (8, 12, 16)),
                        ("radial", (8, 12, 16)),
                    ):
                        hex_results[f"{grid}@{energy:g}"] = hex_panel(
                            packet,
                            energy,
                            grid,
                            groups["independent-waves"]["jobs"],
                            stops,
                        )
                if energy == 40:
                    continue
                k = f"{model}@{energy:g}"
                out = frozen_counts(
                    packet,
                    energy,
                    scored["rows"],
                    panels.get(k, panels[f"{model}@54.4"]),
                    coords,
                    gate["fractions"][f"{energy:g}"],
                )
                delta = (
                    np.asarray(out["frozen"]["orbitals"])[:, 2] - scored["zero_values"]
                )
                out["max_difference_to_production"] = float(max(abs(delta)))
                if (
                    model in ("radial", "angular")
                    and out["max_difference_to_production"] > 1e-8
                ):
                    raise ArithmeticError("Frozen encounter replay differs from Brain")
                real_id = groups["surfaces"]["jobs"][f"surface-real-{model}-{energy:g}"]
                real = bundle(real_id)[1]["surface-counts.json"]
                if (
                    real["rows"] != scored["rows"]
                    or real["zero_values"] != scored["zero_values"]
                ):
                    raise ValueError("Phase transfer changed the detector control")
                # This fixed rotation was selected in the preceding core study.
                counts = np.asarray(
                    real["coefficients"]["b2-6/spin1"]
                ) @ backward_exchange.basis(np.deg2rad(-0.5))
                y = counts[:, 0] / counts[:, 1]
                lo, hi = intervals(real["rows"])
                out["prior_rotation"] = dict(
                    angles=[r["angle"] for r in real["rows"]],
                    excitation=y.tolist(),
                    passes=int(((lo <= y) & (y <= hi)).sum()),
                )
                targets[k] = out
    return dict(targets=targets, hex=hex_results)


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, allow_nan=False))
