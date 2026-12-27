"""Audit what an answer remembers and what the joint observations permit."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ..boundaries.port.wire_study import FILES as BASE
from . import returning as r

D = Path(__file__).parent
FILES = [*BASE, *(D/f for f in ("__init__.py", "protocol.md", "plan-push.json", "returning.py",
         "test_return.py", "../boundaries/port/wire_study.py", "../boundaries/port/dynamics.md")),
         f"rip_queue/studies/agency-recognition.json", f"rip_queue/recipes/agency-recognition-run.json",
         f"rip_queue/recipes/agency-recognition-score.json"]
PARTS = ["tests", *(f"{b}-{m}" for b in range(9) for m in r.MODES)]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_return", r.wire.__package__+".test_wire")
    b, mode = part.split("-")
    return r.evaluate(int(b), mode)


def review(rows):
    flags, curves = [], []
    for b in range(9):
        get = lambda m: rows[f"{b}-{m}"]
        for key in ("success", "answers", "info"):
            if get("mix0")[key] != get("common")[key]:
                flags.append([b, key])
        if (get("blank")["success"] != "1/2" or get("known")["success"] != "1/2"
                or get("fixed")["success"] != get("mix0")["success"]
                or get("constant")["sensory_best"] != get("mix0")["success"]):
            flags.append([b, "controls"])
        curves.append(dict(bits=b, success=[get("mix"+str(j))["success"] for j in range(5)],
                           sensory=get("mix0")["sensory_best"], info=get("mix0")["info"]))
    return dict(flags=flags, tests=rows["tests"]["tests"], curves=curves)


if __name__ == "__main__":
    run("agency-recognition", PARTS, FILES, evaluate, review)
