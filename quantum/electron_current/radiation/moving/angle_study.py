"""Queue boundary for the two calibrated beams and rest control."""
import json
from pathlib import Path

from simulator.lab.direction import audit, trial
from synthesis.consolidation.world.relational.reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = [*(HERE/f for f in ("angle-protocol.md", "observation-push.json", "bismuth.json", "emitter-ring.json")),
         *(Path("simulator/lab")/(f+".py") for f in ("direction", "test_direction", "models", "solvers",
                                                       "observation", "references", "contracts"))]
PARTS = ["tests", *(f"{beam}-{method}" for beam in ("rest", "hydrogen", "lithium")
                    for method in ("gauss", "simpson"))]


def evaluate(part):
    if part == "tests":
        return tests("simulator.lab.test_direction")
    label, method = part.split("-")
    if label == "rest":
        return trial(None, None, method)
    i = {"hydrogen": 0, "lithium": 1}[label]
    beam = json.loads((HERE/"bismuth.json").read_bytes())["ions"][i]
    calibration = json.loads((HERE/"emitter-ring.json").read_bytes())["audit"]["clocks"][i]
    return trial(beam, calibration, method)


if __name__ == "__main__":
    run("emitter-angle", PARTS, FILES, evaluate, audit)
