"""Re-score all historical signed hydrogen controls for both frozen strengths."""

from pathlib import Path
import json
from ..separated_pair import controls
from . import measurements as m


def calculate():
    summary = {}
    work = Path("build/hydrogen-distorted-return")
    for n in (12, 34, 36):
        for mode in ("distorted", "transferred"):
            panels = controls.shell(
                n,
                mode=mode,
                lookup=m.result,
                phase_report=lambda count: m.phase(count, mode),
            )
            (work / f"signed-{mode}-{n}.json").write_text(
                json.dumps(panels, indent=2, allow_nan=False) + "\n"
            )
            summary[f"{n}-{mode}"] = panels["counts"]
    return summary


if __name__ == "__main__":
    from simulator.job_budget import enter

    enter()
    (m.DATA / "historical-scores.json").write_text(
        json.dumps(calculate(), indent=2, allow_nan=False) + "\n"
    )
