"""Keep the planar conservation and radiation comparisons separate from the scalar."""
import json
from pathlib import Path
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import plane

HERE = Path(__file__).parent
FILES = [HERE/"protocol.md", HERE/"forecast-push.json", HERE/"plane.py", HERE/"test_plane.py",
         HERE/"plane-first.json", HERE/"flux.md", HERE/"flux-push.json",
         *(HERE.parent/n for n in ("direction.py", "test_direction.py", "directions.json")),
         Path("gravity/budget_exchange/observations.csv"),
         Path("gravity/budget_exchange/results/comparisons.csv")]
PARTS = ["tests", "control"]+[f"{label}-{i}-{n}" for label in plane.KINDS
                            for i in range(4) for n in plane.PITCH]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_plane")
    if part == "control":
        return tests(__package__.rsplit(".", 1)[0]+".test_direction")
    label, index, pitch = part.split("-")
    return plane.trial(label, int(index), int(pitch))


def review(rows):
    flags, comparison = [], {}
    old = json.loads((HERE/"plane-first.json").read_bytes())["results"]
    discrepancy = 0.
    for key, trial in rows.items():
        if "sample" in trial:
            discrepancy = max(discrepancy, abs(trial["old_flux"]-old[key]["flux"]),
                              np.max(abs(np.subtract(trial["sample"], old[key]["sample"]))))
    if discrepancy > 1e-10:
        flags.append("record")
    for kind in plane.KINDS:
        modes = {}
        for pitch in plane.PITCH:
            trials = [rows[f"{kind}-{i}-{pitch}"] for i in range(4)]
            energy = [r["flux"] for r in trials]
            if max(energy)-min(energy) > 1e-8:
                flags.append(f"rotation-{kind}-{pitch}")
            modes[pitch] = dict(flux=energy[0], variation=max(energy)-min(energy),
                        constraint=max(r["constraint"] for r in trials),
                        balance=max(r["balance"] for r in trials),
                        characteristic=max(r["characteristic"] for r in trials),
                        continuum=max(r["continuum"] for r in trials),
                        cube=max(abs(sum(x["cube"] for x in r["outputs"])-r["flux"]) for r in trials),
                        removed=max(abs(sum(x["no_current"] for x in r["outputs"])-r["flux"]) for r in trials))
        comparison[kind] = modes
    if min(comparison["mixed"][32][k] for k in ("cube", "removed")) <= .01:
        flags.append("adverse")
    return dict(comparison=comparison, discrepancy=discrepancy, flags=flags)


if __name__ == "__main__":
    run("scale-plane", PARTS, FILES, evaluate, review)
