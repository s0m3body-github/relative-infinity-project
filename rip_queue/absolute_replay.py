"""Replay the fixed four-target hydrogen interaction directly against measured counts."""

import json
from pathlib import Path
import sys

import numpy as np

from .backward_ladder import score
from .matrix_detector import WAVES
from .matrix_witness import direct, verify
from .parallel_reductions import parents
from .science import evidence, verdict
from .shape_beams import backward_rows, scale, use_rows


def calibration(witness, energy):
    filename = {"joint-four": "backward_joint_witness.json",
                "refined-absolute": "refined_absolute_witness.json"}[witness]
    seed = json.loads(Path(__file__).with_name(filename).read_bytes())
    return dict(seed, strengths=(np.array(seed["strengths"]) * scale(seed.get("law", "constant"), energy)).tolist())


def replay(model, energy, witness="joint-four"):
    seed = calibration(witness, energy)
    packets, hashes = parents((*WAVES, "hydrogen-matrix-detector"), revision_group=lambda p: "j" in p)
    detector, = [f["matrix-detector.json"] for _, f in packets if "matrix-detector.json" in f]
    waves = [f["pair-matrix.json"] for _, f in packets if "pair-matrix.json" in f]
    if (detector["model"], detector["energy"]) != (model, energy) or any(
        (w["model"], w["energy"]) != (model, energy) for w in waves
    ) or sorted(w["j"] for w in waves) != [0, 1, 2]:
        raise ValueError("Incomplete or mismatched direct-scattering inputs")
    cal = dict(model="joint", energy=54.4, best={"spin-matrix": seed})
    result = verify(detector, [direct(w, cal, "joint") for w in waves])
    rows = result["measurements"]
    if energy in (54.4, 50, 16.5, 100):
        selected = use_rows(detector)
        if witness == "refined-absolute" and energy == 54.4:
            selected = backward_rows("absolute-140", rows, selected)
        focal = [rows.index(r) for r in selected]
    else:
        focal = list(range(len(rows)))
    scored = score(np.array(result["prediction"]), rows, focal)
    return dict(**result, inputs=hashes, checkpoint_sha256=seed["sha256"],
                focal_rows=focal, scores=scored)


if __name__ == "__main__":
    model, energy, *witness = sys.argv[1:]
    evidence("absolute-replay", replay(model, float(energy), *witness))
    verdict("diagnostic")
