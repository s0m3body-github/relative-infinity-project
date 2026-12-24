"""Check all signed simulator records against the previous cavity-memory replay."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def fingerprint(case):
    return hashlib.sha256(
        json.dumps(
            case, sort_keys=True, allow_nan=False, separators=(",", ":")
        ).encode()
    ).hexdigest()


def published_cases(report, fingerprints):
    """Require each member of this preparation's published cohort exactly once."""
    names = [name for prep, name in fingerprints if prep == report["preparation"]]
    selected = [case for case in report["cases"] if case["case"] in names]
    by_name = {case["case"]: case for case in selected}
    if not names or len(selected) != len(names) or set(by_name) != set(names):
        raise ValueError("Replay has a missing or duplicate published case")
    return [by_name[name] for name in names]


def main(out, previous):
    with (HERE / "results/simulator_replay.csv").open() as f:
        prior = {(r["preparation"], r["case"]): r["sha256"] for r in csv.DictReader(f)}
    result = []
    for tag in ("ideal", "trial"):
        name = f"replay-{tag}.json"
        report = json.loads((out / name).read_text())
        if previous:
            archived = json.loads((previous / name).read_text())
            assert report["preparation"] == archived["preparation"]
            prior.update(
                {
                    (archived["preparation"], c["case"]): fingerprint(c)
                    for c in published_cases(archived, prior)
                }
            )
        for c in published_cases(report, prior):
            digest = fingerprint(c)
            key = (report["preparation"], c["case"])
            if digest != prior[key]:
                # Both versions were compared point by point in the integration study.
                audit = (
                    HERE.parents[2]
                    / "foundations/local_dynamics/budget_composition/results/integration_replay.csv"
                )
                with audit.open() as stream:
                    revisions = {
                        (r["preparation"], r["case"]): (
                            r["old_sha256"],
                            r["new_sha256"],
                        )
                        for r in csv.DictReader(stream)
                        if r["case"] == "swap-revival"
                    }
                assert (prior[key], digest) == revisions.get(key), key
            z = c["comparison"]
            result.append(
                dict(
                    preparation=key[0],
                    case=key[1],
                    finite=c["status"],
                    standard=c["standard"]["status"],
                    points=len(z["points"]),
                    unit=z["unit"],
                    finite_rms=z["hajduch_rmse"],
                    standard_rms=z["standard_rmse"],
                    sha256=digest,
                )
            )
    assert len(result) == len(prior) == 26
    with (out / "simulator_replay.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=result[0], lineterminator="\n")
        w.writeheader()
        w.writerows(result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/shared-phase"))
    p.add_argument("--previous", type=Path)
    a = p.parse_args()
    main(a.out, a.previous)
