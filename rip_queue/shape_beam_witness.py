"""Directly replay fixed D1 checkpoints with their own beam-energy scaling."""

import json
from pathlib import Path
import sys
import numpy as np
from .matrix_detector import WAVES
from .matrix_witness import direct, verify
from .parallel_reductions import parents
from .science import evidence, verdict
from .shape_beams import scale

RECIPES = ("hydrogen-beam-witness", "hydrogen-beam-witness-small", "hydrogen-beam-witness-large")


def replay(mode, law, model, energy, args):
    seed = json.loads(Path(__file__).with_name("shape_beam_witnesses.json").read_bytes())[law]
    p = (np.array(seed["strengths"])*scale(law,energy)).tolist()
    if mode == "direct":
        packets, hashes = parents(WAVES)
        ((_, files),) = packets
        w = files["pair-matrix.json"]
        if (w["model"],w["energy"],w["j"]) != (model,energy,int(args[0])):
            raise ValueError("Wrong incoming sector")
        result = direct(w, dict(model="joint",energy=54.4,best={
            "spin-matrix":dict(strengths=p,score=seed["score"])}), "joint")
    elif mode == "score":
        packets, hashes = parents((*RECIPES,"hydrogen-matrix-detector"),revision_group=lambda q:"j" in q)
        (record,) = [f["matrix-detector.json"] for _,f in packets if "matrix-detector.json" in f]
        waves = [f["beam-direct.json"] for _,f in packets if "beam-direct.json" in f]
        if (record["model"],record["energy"]) != (model,energy) or any(
            w["seed"] != seed["sha256"] or w["law"] != law or w["parameters"] != p for w in waves
        ):
            raise ValueError("Different incident energy or frozen interaction")
        result = verify(record,waves)
    else:
        raise ValueError(mode)
    evidence("beam-"+mode,dict(**result,inputs=hashes,seed=seed["sha256"],law=law))
    verdict("diagnostic")


if __name__ == "__main__":
    mode,law,model,energy,*args = sys.argv[1:]
    replay(mode,law,model,float(energy),args)
