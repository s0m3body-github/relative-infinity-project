"""Independent pre-2019 calibration of each fixed external torque choice."""

import argparse
from pathlib import Path

from ..interior.fit import solve

HERE = Path(__file__).parent
WORK = Path("build/lunar-attitude")
SWITCHES = {
    "control": (False, 0),
    "figure": (True, 0),
    "precession": (False, 1),
    "combined": (True, 1),
    "reversed": (False, -1),
    "combined_reversed": (True, -1),
}

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("label", choices=list(SWITCHES)[1:])
    p.add_argument("--workers", type=int, default=5)
    p.add_argument("--out", type=Path, default=WORK)
    a = p.parse_args()
    figure, geodetic = SWITCHES[a.label]
    solve(
        "both",
        0.5,
        0.25,
        a.workers,
        a.out,
        figure=figure,
        geodetic=geodetic,
        label=a.label,
    )
