"""Keep the early missed writes and the entire population after each use."""
from itertools import product
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .binary_study import D, FILES as BASE
from . import sequence as q

FILES = [*BASE, *(D/f for f in ("binary_study.py", "binary.json", "writes.json", "sequence-plan.md",
         "sequence-push.json", "sequence.py", "test_sequence.py")),
         f"rip_queue/studies/memory-sequence.json", f"rip_queue/recipes/memory-sequence-run.json",
         f"rip_queue/recipes/memory-sequence-score.json"]
MAIN = "far-55-4"
SAMPLES = ("100", "99", "90", "50", "0")
SCANS = ("0", "1", "10", "100", "1000")
PARTS = ["tests", "controls", "stopped", "sensitivity",
         *("joint-"+"".join(x) for x in product("01", repeat=4)),
         *(f"scan-{a}-{b}" for a in SAMPLES for b in SCANS)]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_sequence")
    if part == "controls":
        return dict(controls=q.controls(MAIN), flags=[])
    if part == "sensitivity":
        report = {}
        for k, row in q.archive("writes.json").items():
            if k != "tests":
                d = q.controls(k)
                report[k] = dict(accuracy=d["learned"]["accuracy"], next=d["learned"]["next"],
                                 gain=d["learned"]["pair"]-d["plain"]["pair"])
        return dict(report=report, flags=[])
    if part == "stopped":
        report = {k: {str(t): q.stopped(k, t) for t in (128, 1024, 4096, 16384)}
                  for k, x in q.archive("binary.json").items() if "trace" in x}
        return dict(report=report, flags=[])
    if part.startswith("joint-"):
        return q.joint(*map(int, part.split("-")[1]))
    _, vis, storage = part.split("-")
    scans = {s: q.screen(MAIN, int(vis)/100, int(storage)/100000, int(s)/100000) for s in SCANS}
    return dict(scans=scans, flags=[s for s, row in scans.items() if row["flags"]])


def review(rows):
    x = rows["controls"]["controls"]
    match = max(abs(x["matched"][k]-x["learned"][k]) for k in x["learned"])
    return dict(flags=["fresh"] if match > 1e-11 else [], tests=rows["tests"]["tests"],
                match=match, target=x["learned"]["accuracy"] >= .95,
                before=x["plain"], after=x["learned"], flip=x["flipped"], alternating=x["alternating"],
                joint={k: max(t.get("checks", {}).get(k, 0.) for t in rows.values())
                       for k in ("reduced", "returned", "tagged", "copied")},
                stopped=rows["stopped"]["report"]["on-55-512"]["1024"],
                accurate={j: {s: v["history"]["1024"]["accuracy"] for s, v in data["scans"].items()}
                          for j, data in rows.items() if "scans" in data})


if __name__ == "__main__":
    run("memory-sequence", PARTS, FILES, evaluate, review)
