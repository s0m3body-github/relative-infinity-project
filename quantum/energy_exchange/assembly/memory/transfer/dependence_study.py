"""What the reference knows versus which spin losses damage its return."""
import json
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .handoff_study import FILES as BASE, D, SCALE
from . import dependence as d

FILES = [*BASE, *(D/f for f in ("handoff_study.py", "handoff.json", "dependence-plan.md",
                                "dependence-push.json", "test_dependence.py", "dependence.py")),
         f"rip_queue/studies/memory-dependence.json", f"rip_queue/recipes/memory-dependence-run.json",
         f"rip_queue/recipes/memory-dependence-score.json"]
PARTS = ["tests", *("lap"+str(i) for i in range(13)), *("noise"+str(i) for i in range(9))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_dependence")
    if part.startswith("noise"):
        return d.loss(SCALE[int(part[5:])])
    return d.locate(int(part[3:]))


def review(rows):
    data = json.loads((D/"handoff.json").read_text())["audit"]["axes"]
    series = []
    error = max(r.get("error", 0.) for r in rows.values())
    for i in range(13):
        r = rows["lap"+str(i)]
        words = [data[k][i-1][1:] if i else k+"III" for k in "XYZ"]
        for k, s in r["subsets"].items():
            expected = "".join(axis for axis, word in zip("XYZ", words)
                               if all(x == "I" or str(j) in k for j, x in enumerate(word)))
            if expected != s["axes"]:
                raise ValueError("subset disagrees with operator evolution")
        for j, changes in enumerate(r["changes"]):
            for op, score in changes.items():
                preserved = [a[j] in ("I", op) for a in words]
                error = max(error, abs(score["overlap"]-(1+sum(preserved))/4),
                            abs(score["read"]-(1+int(preserved[0]))/2))
        series.append(dict(visible=r["visible"], full=r["full"], sensitive=r["sensitive"],
                           loss=[round(x["blank"]["overlap"], 9) for x in r["changes"]]))
    return dict(flags=["axis"] if error > 1e-10 else [], error=error, tests=rows["tests"]["tests"],
                series=series, noise=[rows["noise"+str(i)] for i in range(9)])


if __name__ == "__main__":
    run("memory-dependence", PARTS, FILES, evaluate, review)
