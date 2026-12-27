"""Audit binary-only dynamics and the deliberate absence of pair compensation."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .write_study import D, FILES as BASE
from . import binary as b

FILES = [*BASE, *(D/f for f in ("write_study.py", "binary-plan.md", "binary-push.json",
         "binary.py", "test_binary.py")),
         f"rip_queue/studies/memory-binary.json", f"rip_queue/recipes/memory-binary-run.json",
         f"rip_queue/recipes/memory-binary-score.json"]
GAPS = (8, 16, 32, 64, 128, 256, 512)
PARTS = ["tests", *(f"{s}-{a}-{g}" for s in ("on", "off") for a in (40, 55) for g in GAPS),
         *(f"{s}-55-{g}" for s in ("wide", "long") for g in (32, 128, 256)),
         *(f"one-{g}" for g in GAPS)]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_binary")
    if part.startswith("one"):
        gap = int(part.split("-")[1])
        pairs = {key: b.isolated(gap, key == "on") for key in ("on", "off")}
        return dict(pair=pairs, flags=[k for k, x in pairs.items() if x["drift"] > 1e-8])
    size, angle, gap = part.split("-")
    n = 384 if size in ("wide", "long") else 256
    t = 36 if size == "long" else 24
    return b.trial(n, t, int(angle)/100, int(gap), size != "off", angle == "55" and gap == "32")


def review(rows):
    results = {}
    for part in PARTS[1:]:
        r = rows[part]
        if "pair" in r:
            continue
        x, y = (r["trace"][s][-1] for s in ("even", "odd"))
        results[part] = dict(even=x["mark"], odd=y["mark"], target=x["target"], error=x["error"],
                             excited=x["intermediate"], leakage=y["intermediate"],
                             low=x["low_error"], full=x["full_error"], dark_full=y["full_error"])
    return dict(flags=[], tests=rows["tests"]["tests"], comparison=results,
                isolated={g: rows[f"one-{g}"]["pair"] for g in GAPS},
                checks={k: max(x.get("checks", {}).get(k, 0.) for x in rows.values())
                        for k in ("tail", "invariant", "exchange", "reverse", "fringe")})


if __name__ == "__main__":
    run("memory-binary", PARTS, FILES, evaluate, review)
