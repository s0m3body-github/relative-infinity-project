"""Descriptive audit of the frozen measurement table. No new physical scores."""
from collections import Counter
from decimal import Decimal
import json
from statistics import median

from .catalogue import ROOT, SPECS, read, verify_pin
from .validation import historical

COLLISIONS = "Electron–hydrogen collisions"


def magnitude(value):
    if not value.strip():
        return None
    x = Decimal(value)
    if not x.is_finite() or x < 0:
        raise ValueError(f"Invalid magnitude {value}")
    return x


def describe(rows):
    if len({r["preparation"] for r in rows}) != 1 or len({r["case"] for r in rows}) != len(rows):
        raise ValueError("Expected distinct cases from one preparation")
    lengths = [int(r["records"]) for r in rows]
    if min(lengths) < 1:
        raise ValueError("Expected positive record counts")
    verdicts = Counter()
    identical, missing_difference = [], []
    candidate, collisions, higher, missing = [], [], [], []
    for r in rows:
        case = r["case"]
        verdict = r["hajduch_verdict"], r["reference_verdict"]
        if not set(verdict) <= {"PASS", "GAP"}:
            raise ValueError(f"Unknown verdict for {case}")
        verdicts["/".join(verdict)] += 1
        if verdict == ("PASS", "PASS"):
            gap = magnitude(r["maximum_absolute_model_difference"])
            if gap is None:
                missing_difference.append(case)
            elif gap == 0:
                identical.append(case)
        if verdict == ("PASS", "GAP"):
            candidate.append(case)
            if r["reference_family"] == COLLISIONS:
                collisions.append(case)
            a, b = magnitude(r["hajduch_rmse"]), magnitude(r["reference_rmse"])
            if a is None or b is None:
                missing.append(case)
            elif a > b:
                higher.append(case)

    return dict(cases=len(rows), verdicts=dict(verdicts),
                distinct_source_strings=len({r["source"] for r in rows}),
                distinct_criterion_strings=len({r["criterion"] for r in rows}),
                identical_joint=sorted(identical), missing_joint_difference=sorted(missing_difference),
                records=dict(median=median(lengths), one=lengths.count(1),
                             at_most_four=sum(n <= 4 for n in lengths),
                             at_most_five=sum(n <= 5 for n in lengths)),
                electron_hydrogen=sum(r["reference_family"] == COLLISIONS for r in rows),
                candidate_only=dict(cases=sorted(candidate), electron_hydrogen=sorted(collisions),
                                    higher_rmse=sorted(higher), missing_rmse=sorted(missing)))


def profile():
    spec = read(SPECS/"register.json")
    verify_pin(ROOT, spec["table"], spec["sha256"])
    verify_pin(ROOT, spec["source_labels"], spec["source_labels_sha256"])
    by = {prep: describe(historical(prep)) for prep in spec["preparations"]}
    if any(p["cases"] != spec["cases"] for p in by.values()):
        raise ValueError("Incomplete register")
    return dict(mode="archive", table=spec["table"], sha256=spec["sha256"],
                verdict_order=["candidate", "reference"], preparations=by)


if __name__ == "__main__":
    print(json.dumps(profile(), allow_nan=False, indent=2, sort_keys=True))
