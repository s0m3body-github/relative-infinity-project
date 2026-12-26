"""Check the direct evolution first. The comparison with Arb is made separately."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import wave

N = (20, 40, 80)
PARTS = ["tests"]+[f"{j}-{n}" for n in N for j in (0, 13, 14, 15)]
FILES = [Path(__file__).with_name(k) for k in ("wave.py", "test_wave.py", "protocol.md", "forecast-push.json")]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_wave")
    return wave.trial(*map(int, part.split("-")))


def review(rows):
    flags = []
    a, b, c = [rows[f"0-{n}"]["relative"] for n in N]
    if not a > b > c or c >= .002:
        flags.append("exact wave")
    contrasts = {}
    for n in N:
        first, last = (rows[f"{j}-{n}"]["sites"] for j in (13, 15))
        contrasts[n] = [x-y for x, y in zip(first, last, strict=True)]
        if not wave.resolved(first, last):
            flags.append("common detector")
    return dict(flags=flags, signed=contrasts, sites=[24, 36, 48, 60])


if __name__ == "__main__":
    run("hidden-characteristic", PARTS, FILES, evaluate, review)
