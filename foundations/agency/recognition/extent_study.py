"""What can local streams reveal without the external component map?"""
from pathlib import Path
import json
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import extent as e
from .ring_study import FILES as BASE

D = Path(__file__).parent
FILES = [*BASE, *(D/f for f in ("ring_study.py", "ring.json", "extent-plan.md", "extent-push.json",
         "extent.py", "test_extent.py")),
         f"rip_queue/studies/agency-extent.json", f"rip_queue/recipes/agency-extent-run.json",
         f"rip_queue/recipes/agency-extent-score.json"]
CYCLES = [f"words-{n}" for n in range(3, 15)]
FORMED = [f"{n}-{b}-{k}" for n in e.ring.SIZES for b in e.ring.WIDTHS for k in ("live", "copy")]
PARTS = ["tests", *CYCLES, *FORMED]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_extent", __package__+".test_ring")
    if part.startswith("words-"):
        return e.rotating(int(part[6:]))
    n, b, mode = part.split("-")
    old = json.loads((D/"ring.json").read_bytes())["results"][part]["before"]["16"]
    return e.formed(int(n), int(b), mode, old)


def review(rows):
    flags = []
    summaries = {}
    for part in FORMED:
        z = rows[part]
        world = [z["challenges"][str(t)]["wrong_worlds"] for t in range(4)]
        if z["clean_errors"] > z["cycles"]*z["n"]:
            flags.append(part)
        summaries[part] = dict(clean=z["clean_errors"], contaminated=world, cycles=z["cycles"])
    return dict(flags=flags, tests=rows["tests"]["tests"], states=summaries,
                tapes={k: rows[k]["correct"] for k in CYCLES})


if __name__ == "__main__":
    run("agency-extent", PARTS, FILES, evaluate, review)
