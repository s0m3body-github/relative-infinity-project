"""Check both signs twice before crediting a separation."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .turn_study import D, FILES as TURN, evaluate as old_checks
from .split import resolve

FILES = [*TURN, *(D/f for f in ("turn_study.py", "turn.json", "split-plan.md", "split-push.json",
                                "split.py", "test_split.py")),
         f"rip_queue/studies/present-split.json", f"rip_queue/recipes/present-split-run.json",
         f"rip_queue/recipes/present-split-score.json"]
PARTS = ["tests", *(f"{j}-{n}" for n in (8, 16, 32) for j in range(480, 497)),
         *(f"{j}-64" for j in (482, 484, 486))]


def evaluate(part):
    if part == "tests":
        first, extra = old_checks("tests"), tests(__package__+".test_split")
        return dict(tests=first["tests"]+extra["tests"], flags=first["flags"]+extra["flags"])
    j, n = map(int, part.split("-"))
    z = resolve(j/2, n)
    return dict(**z, flags=[] if z["early"]["core"] and z["late"]["core"] else ["returns"])


def review(rows):
    by_pitch = {}
    for n in (8, 16, 32, 64):
        cases = sorted((r for r in rows.values() if r.get("n") == n), key=lambda r:r["d"])
        signs = {}
        for tag in ("early", "late"):
            for key in ("matter", "velocity", "core"):
                def positive(c):
                    z = c[tag][key]
                    return bool(z and (z[1] > 0 if key == "core" else z > 0))
                signs[tag+"_"+key] = next((r["d"] for r in cases if positive(r)), None)
        signs["both"] = [c["d"] for c in cases if c["early"]["opposes"] and c["late"]["opposes"]]
        by_pitch[str(n)] = signs
    common = sorted(set(by_pitch["16"]["both"]) & set(by_pitch["32"]["both"]))
    return dict(tests=rows["tests"]["tests"], readings=by_pitch, common=common,
                flags=[] if common else ["separation"])


if __name__ == "__main__":
    run("present-split", PARTS, FILES, evaluate, review)
