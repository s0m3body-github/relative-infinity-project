"""All launches, including ones with no mark and ones with no pair."""
from pathlib import Path
import json
from ..node_study import D as A, FILES as BASE, SIZES
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import write as w

D = Path(__file__).parent
FILES = [*BASE, A/"node_study.py", A/"nodes.json", *(D/f for f in ("__init__.py", "protocol.md",
         "plan-push.json", "write.py", "test_write.py")),
         f"rip_queue/studies/memory-write.json", f"rip_queue/recipes/memory-write-run.json",
         f"rip_queue/recipes/memory-write-score.json"]
H = (0, 1, 2, 4, 6, 8, 12, 16)
PARTS = ["tests", *(f"{s}-{a}-{h}" for s in ("main", "long") for a in (40, 55) for h in H),
         "short-55-4", "large-55-4", "far-55-4"]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_write")
    s, a, h = part.split("-")
    t, n = SIZES[s]
    return w.trial(n, t, int(a)/100, int(h)/2, h == "4" and s in ("main", "short"))


def review(rows):
    plain = json.loads((A/"nodes.json").read_text())["results"]
    report, original = {}, 0.
    for key in PARTS[1:]:
        r = rows[key]
        ref = plain[key.rsplit("-", 1)[0]+"-plain"]["series"]
        x = r["trace"][-1]
        z = x["even"]
        for label in (("odd",) if r["h"] else ("odd", "even")):
            for a, b in zip(r["trace"], ref[label], strict=True):
                for name in ("energy", "contact", "separated"):
                    original = max(original, abs(a[label][name]-b[name]))
        report[key] = dict(mark=z["mark"], odd=x["odd"]["mark"], late=r["trace"][-2]["even"]["mark"],
                           pair=z["separated"], marked_pair=z["marked_pair"], copy=z["echo_copy"],
                           baseline=ref["even"][-1]["separated"])
    return dict(flags=["baseline"] if original > 1e-10 else [], tests=rows["tests"]["tests"],
                original=original, comparison=report,
                checks={k: max(x.get("checks", {}).get(k, 0.) for x in rows.values())
                        for k in ("tail", "dark", "invariant", "fringe", "collection", "reverse")})


if __name__ == "__main__":
    run("memory-write", PARTS, FILES, evaluate, review)
