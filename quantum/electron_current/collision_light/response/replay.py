"""Verify the frozen 192 reports and record the result of both expanded measurement replays."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re

from simulator import parity
from ...radiation.plaquette_replay import canonical_hash
from .experiment import HERE


def verify(folder):
    prior = HERE.parents[1] / "radiation/results/plaquette/replay.json"
    previous = json.loads(prior.read_text())
    output = {"previous_case_count": 192, "preparations": {}}
    for prep in parity.PREPARATIONS:
        reports = json.loads((folder / f"check-{prep}.json").read_text())["cases"]
        gate = json.loads((folder / f"parity-{prep}.json").read_text())
        old = canonical_hash(reports[:192])
        if old != previous["preparations"][prep]["reports_sha256"]:
            raise ValueError(f"{prep} changed a preceding report")
        if gate != parity.assess(reports, prep):
            raise ValueError(f"{prep} has an outdated priority register")
        output["preparations"][prep] = dict(
            cases=len(reports),
            preceding_sha256=old,
            reports_sha256=canonical_hash(reports),
            reference_passing_cases=gate["reference_passing_cases"],
            verdicts=dict(
                sorted(
                    Counter(
                        r["status"] + "/" + r["standard"]["status"] for r in reports
                    ).items()
                )
            ),
            priority_entries=len(gate["targets"]),
            open_entries=gate["open_targets"],
            protocols_to_review=gate["protocols_to_review"],
            by_scope={
                scope: dict(
                    sorted(
                        Counter(
                            t["status"] for t in gate["targets"] if t["scope"] == scope
                        ).items()
                    )
                )
                for scope in ("case", "component", "calibration")
            },
        )
        if prep == "ideal":
            output["new_reports"] = reports[192:]
        elif output["new_reports"] != reports[192:]:
            raise ValueError("The collision calibrations differ across preparations")
    unit = (folder / "unit.log").read_text()
    if not unit.strip().endswith("OK"):
        raise ValueError("The full implementation suite has outstanding errors")
    output["implementation_tests"] = int(re.search(r"Ran (\d+) tests", unit)[1])
    output["data_sha256"] = {
        str(p.relative_to(HERE)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(
            [*HERE.glob("*.csv"), *HERE.glob("data/*.json"), HERE / "protocol.txt",
             HERE / "external-calibration.json"]
        )
    }
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    args.output.write_text(
        json.dumps(verify(args.folder), indent=2, ensure_ascii=False, allow_nan=False)
        + "\n"
    )
