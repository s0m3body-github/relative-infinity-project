"""Reproduce the actual local detector errors and test a history bit."""
import json
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from simulator.present.receiver import challenge
from .field_study import CASES, D, FILES as FIELD, N

FILES = [*FIELD, D/"field_study.py", D/"field.json", D/"receiver-plan.md",
         D/"receiver-push.json", D/"test_receiver.py", "simulator/present/receiver.py",
         f"rip_queue/studies/present-receiver.json", f"rip_queue/recipes/present-receiver-run.json",
         f"rip_queue/recipes/present-receiver-score.json"]
PARTS = ["tests", *("pulse"+str(i) for i in range(len(CASES)*len(N)))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_field", __package__+".test_receiver")
    old = json.loads((D/"field.json").read_text())["results"][part]
    n, v, u, a = (old[k] for k in ("n", "speed", "u", "a"))
    r = challenge(n, v, u, a)
    flags = []
    if (r["turn"] != old["probe"]["turn"] or
            any(abs(r["old"][k]-old["probe"][k]) > 1e-12 for k in ("arrival", "phase"))):
        flags.append("original")
    if (r["old"]["side"] == "right") != (r["old"]["arrival"]-r["turn"] == 1/n):
        flags.append("diagnosis")
    if r["new"]["side"] != "left" or not r["turn"] < r["reentry"] < r["new"]["arrival"]:
        flags.append("edge")
    if r["old"]["side"] == "left" and r["new"] != r["old"]:
        flags.append("lost")
    return dict(n=n, speed=v, u=u, a=a, **r, flags=flags)


def review(rows):
    runs = [r for k, r in rows.items() if k != "tests"]
    errors = {k: [max(abs(r[k]["wrapped_error"]) for r in runs if r["n"] == n) for n in N]
              for k in ("old", "new")}
    counts = {k: sum(r[k]["side"] == "right" for r in runs) for k in errors}
    kept = sum(r["old"] == r["new"] for r in runs)
    ok = counts == dict(old=26, new=0) and kept == 54 and errors["new"][-1] < errors["new"][0]
    return dict(tests=rows["tests"]["tests"], worst=errors, wrong=counts, unchanged=kept,
                flags=[] if ok else ["edge prediction"])


if __name__ == "__main__":
    run("present-receiver", PARTS, FILES, evaluate, review)
