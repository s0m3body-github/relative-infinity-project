"""Check both individual legs, both pole calculations and the controlled reductions."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import doublet as d, medium
from .internal_study import CORE

HERE = Path(__file__).parent
FILES = [*CORE, medium.ARCHIVE, d.PARENT, *(HERE/n for n in
         ("internal_study.py", "medium.py", "test_medium.py", "doublet.py",
          "test_doublet.py", "doublet.md", "doublet-push.json", "directions.json"))]
PARTS = ["tests", "control"]+[f"{kind}-{n}-{case}-{grid}"
        for kind in medium.TYPES for n in (1, 2, 3) for case in d.ETAS for grid in ("fine", "wide")]


def evaluate(part):
    if part in ("tests", "control"):
        return tests(__package__+(".test_doublet" if part == "tests" else ".test_medium"))
    kind, n, case, grid = part.split("-")
    return d.trial(kind, int(n), case, grid)


def review(rows):
    flags, comparison, remap = [], {}, 0.
    for kind in medium.TYPES:
        for n in (1, 2, 3):
            prefix = f"{kind}-{n}"
            def sample(case, tag, geometry="30-8", grid="fine"):
                return rows[f"{prefix}-{case}-{grid}"]["variants"][tag]["samples"][geometry]
            for case in d.ETAS:
                for geometry in ("30-8", "100-8"):
                    remap = max(remap, abs(sample(case, "both", geometry)["ratio"]-
                                           sample(case, "both", geometry, "wide")["ratio"]))
            growth = sample("tiny", "free")["beat"]/sample("small", "free")["beat"]
            change = sample("tiny", "both")["beat"]-sample("small", "both")["beat"]
            if n == 3 and (not 9 <= growth <= 11 or abs(change) >= .001):
                flags.append("growth-"+prefix)
            comparison[prefix] = dict(growth=growth, change=change,
                ratios={tag: [sample(t, tag)["ratio"] for t in d.ETAS] for tag in d.TAGS})
    if remap >= .01:
        flags.append("remap")
    return dict(comparison=comparison, remap=remap,
                parent=max(v["parent"] for v in rows.values() if "parent" in v),
                check=max(v["check"] for v in rows.values() if "check" in v), flags=flags)


if __name__ == "__main__":
    run("scale-doublet", PARTS, FILES, evaluate, review)
