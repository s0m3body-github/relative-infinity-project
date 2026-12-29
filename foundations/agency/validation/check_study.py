"""Compare the released recording summaries and quantify exact sign sensitivity."""
import json
from pathlib import Path

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ..duration.reproduce_movie import REFERENCE, REPLAY, difference, verify_inputs
from .sensitivity import design, plan

HERE = Path(__file__).parent
PARTS = ["tests", *map(str, range(4))]


def compare_archives():
    left, right = [json.loads(p.read_text()) for p in (REFERENCE, REPLAY)]
    gap = difference(left, right)
    verify_inputs(left["sources"], include_data=False)
    if left["audit"]["flags"] or "jackknife_replicates" in left["audit"]:
        raise ValueError("unexpected movie release")
    return dict(max_difference=gap, verdict=left["audit"]["decision"])


def evaluate(part):
    if part == "tests":
        return dict(**tests(__package__ + ".test_sensitivity"), movie=compare_archives())
    return dict(flags=[], sizes=[design(n) for n in range(int(part)+1, 161, 4)])


def review(rows):
    results = plan([r for part in PARTS[1:] for r in rows[part]["sizes"]])
    return dict(**results, **rows["tests"])


if __name__ == "__main__":
    files = [HERE/"sensitivity.py", HERE/"test_sensitivity.py", REFERENCE, REPLAY,
             REFERENCE.parent/"reproduce_movie.py"]
    run("agency-evidencecheck", PARTS, files, evaluate, review)
