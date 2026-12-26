"""Light tests, changes of frame, directional stresses and a missing record."""
from pathlib import Path
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import direction as d

HERE = Path(__file__).parent
FILES = [*(HERE/n for n in ("protocol.md", "forecast-push.json", "direction.py",
                            "test_direction.py", "medium.json")), *d.INPUTS]
PARTS = ["tests", "optical", "ambiguity", "axes"]
PARTS += [f"{i}-{j}" for i in range(12) for j in range(len(d.BOOSTS))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_direction")
    if part == "optical":
        return d.optical()
    if part == "ambiguity":
        return d.ambiguity()
    if part == "axes":
        return dict(icosa=d.design(d.axes("icosa")), cube=d.design(d.axes("cube")), flags=[])
    i, j = map(int, part.split("-"))
    return d.trial(i, j)


def review(rows):
    flags = []
    trials = [r for r in rows.values() if "values" in r]
    witness = rows["ambiguity"]
    if (witness["projection_difference"] > 1e-10 or
            np.max(abs(np.subtract(witness["rest"], [4., 6.]))) > 1e-10):
        flags.append("missing-trace")
    if rows["axes"]["icosa"]["rank"] != 6 or rows["axes"]["cube"]["rank"] != 3:
        flags.append("span")
    for item in rows["optical"]["observations"]:
        if [x["passes"] for x in item["rows"]] != [False, False, True]:
            flags.append("optics")
    controls = {(i, j): v for i, j, v, _ in rows["0-0"]["values"]}
    null = [controls[4, k] for k in (4, 6, 5)]
    if np.max(abs(np.subtract(null, [0., 2., 8.]))) > 1e-10:
        flags.append("null")
    return dict(pairs=sum(len(r["values"]) for r in trials), null=null,
                maximum={k: max(r[k] for r in trials) for k in
                         ("error", "invariant", "reciprocal", "no_current", "cube")},
                scalar_error=np.max([r["scalar"] for r in trials], axis=0).tolist(), flags=flags)


if __name__ == "__main__":
    run("scale-direction", PARTS, FILES, evaluate, review)
