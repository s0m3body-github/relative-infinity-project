"""Collect matched online learning and counterfactual paths."""
from . import learner as lab
from .batch import submit, tests

SEEDS = [f"s{i}" for i in range(64)]
PATHS = [f"h{i}" for i in range(2, 22)]


def evaluate(k):
    if k == "tests":
        return tests(__package__+".test_learner")
    i = int(k[1:])
    return lab.cohort(i) if k[0] == "s" else lab.histories(i//2, i%2)


def review(rows):
    sample = [rows[k] for k in SEEDS]
    return dict(flags=[k for k, r in rows.items() if r["flags"]],
                tests=rows["tests"]["tests"],
                totals={key: sum(r[key] for r in sample) for key in
                        ("rounds", "held", "early", "complete", "deadline_changes",
                         "revisions", "flips", "sensitive")},
                held_hits={key: sum(r[key][0] for r in sample) for key in ("before", "after")},
                differences={mode: sum(r["route_diff"][mode] for r in sample)
                             for mode in sample[0]["route_diff"]},
                exhaustive=sum(rows[k]["paths"] for k in PATHS),
                longest=rows[PATHS[-1]])


if __name__ == "__main__":
    submit("agency-selfread", SEEDS+PATHS, ["learner.py", "test_learner.py"], evaluate, review)
