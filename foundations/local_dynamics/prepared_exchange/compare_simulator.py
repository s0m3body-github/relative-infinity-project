"""Compare all live signed measurements to the pre-integration simulator replay."""

import argparse
import json
from pathlib import Path

from foundations.local_dynamics.phase_carrier.study import save, table
from quantum.energy_exchange.shared_phase.replay import fingerprint, published_cases


def run(previous, current):
    source = (
        Path(__file__).resolve().parents[3]
        / "quantum/energy_exchange/shared_phase/results/simulator_replay.csv"
    )
    original = {(r["preparation"], r["case"]): r["sha256"] for r in table(source)}
    archived_swap = json.loads(
        (Path(__file__).resolve().parent / "data/archived_swap.json").read_text()
    )
    rows = []
    for tag in ("ideal", "trial"):
        file = f"replay-{tag}.json"
        new = json.loads((current / file).read_text())
        preparation = new["preparation"]
        new_cases = published_cases(new, original)
        if previous is None:
            # For identical records the historical hash authenticates every bit.
            # The one changed record has its complete old signed report archived.
            old_cases = [
                archived_swap if c["case"] == "swap-revival" else c
                for c in new_cases
            ]
        else:
            old = json.loads((previous / file).read_text())
            assert old["preparation"] == preparation
            old_cases = published_cases(old, original)
        for a, b in zip(old_cases, new_cases, strict=True):
            name = a["case"]
            assert fingerprint(a) == original[preparation, name]
            assert all(
                a[k] == b[k]
                for k in ("case", "source", "status", "standard", "criterion")
            )
            old_points = a["comparison"]["points"]
            new_points = b["comparison"]["points"]
            changes = []
            for p, q in zip(old_points, new_points, strict=True):
                assert all(
                    p[k] == q[k]
                    for k in (
                        "observed",
                        "observed_se",
                        "setting",
                        "standard",
                        "standard_minus_observed",
                    )
                )
                changes.extend(
                    abs(p[k] - q[k])
                    for k in (
                        "hajduch",
                        "hajduch_minus_standard",
                        "hajduch_minus_observed",
                    )
                )
            if name == "swap-revival":
                assert max(changes) < 1e-9
            else:
                assert a == b
            rows.append(
                dict(
                    preparation=preparation,
                    case=name,
                    points=len(new_points),
                    verdict=b["status"],
                    max_signed_change=max(changes),
                    old_sha256=fingerprint(a),
                    new_sha256=fingerprint(b),
                )
            )
    assert {(r["preparation"], r["case"]) for r in rows} == set(original)
    save(current / "integration_replay.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--previous", type=Path)
    parser.add_argument("--out", type=Path, default=Path("build/budget-composition"))
    args = parser.parse_args()
    run(args.previous, args.out)
