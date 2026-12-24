"""Verify the frozen reports and reproduce the new measurement and priority summaries."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re

from simulator import parity
from ....radiation.plaquette_replay import canonical_hash
from .measurements import HERE


def verify(folder, previous_archive=HERE.parent / "replay.json", inputs=None):
    previous = json.loads(previous_archive.read_text())["preparations"]
    count = previous["ideal"]["cases"]
    output = dict(previous_case_count=count, preparations={})
    for prep in parity.PREPARATIONS:
        rows = json.loads((folder / f"check-{prep}.json").read_text())["cases"]
        old = canonical_hash(rows[:count])
        if old != previous[prep]["reports_sha256"]:
            raise ValueError(f"{prep} changed a preceding measured report")
        gate = json.loads((folder / f"parity-{prep}.json").read_text())
        if gate != parity.assess(rows, prep) or gate["protocols_to_review"]:
            raise ValueError(f"{prep} priority register needs review")
        output["preparations"][prep] = dict(
            cases=len(rows),
            preceding_sha256=old,
            reports_sha256=canonical_hash(rows),
            reference_passing_cases=gate["reference_passing_cases"],
            open_entries=gate["open_targets"],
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
            verdicts=dict(
                sorted(
                    Counter(
                        r["status"] + "/" + r["standard"]["status"] for r in rows
                    ).items()
                )
            ),
        )
        if prep == "ideal":
            output["new_reports"] = rows[count:]
        elif rows[count:] != output["new_reports"]:
            raise ValueError("The collision preparations differ")
    log = (folder / "unit.log").read_text()
    if not log.rstrip().endswith("OK"):
        raise ValueError("The full test log is incomplete")
    output["implementation_tests"] = int(re.search(r"Ran (\d+) tests", log)[1])
    if inputs is None:
        inputs = (
            HERE / "orbitals.csv",
            HERE / "phase54.csv",
            *sorted(HERE.glob("*protocol.txt")),
            HERE.parent / "data/target34.json",
            HERE.parent / "data/target36.json",
            HERE.parent / "mixture_pixels.csv",
        )
    output["inputs_sha256"] = {
        str(p.relative_to(HERE.parent)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in inputs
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
