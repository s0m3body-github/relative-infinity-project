"""Two orientations for the kinematic conditions in Bancal et al., Appendix E."""
from fractions import Fraction as F
import json
from itertools import product
from math import hypot
import numpy as np
from . import rate

ERROR = F(9, 50)
EARLY, LATE = F(7, 5), F(14, 5)
PARTS = ("cones", "narrow", "wide", "positive", "negative", "edge", "evidence")


def certificate(width=6, error=ERROR):
    """Corner times, exact squared intervals. Lengths in short sides, c = 1."""
    stations = dict(A=(width, 1), D=(width, 0), B=(0, 1), C=(0, 0))
    receipts = {}
    valid = True
    for omit, y in (("D", 4), ("A", -3)):
        for name, (sx, sy) in stations.items():
            squared = sx*sx+(sy-y)**2
            # The excluded station chooses as early as possible. Others report late.
            dt = 7+error if omit == name else 7-error-(LATE if name in "BC" else 0)
            gap = squared-dt*dt if name == omit else dt*dt-squared
            valid &= dt > 0 and gap > 0
            receipts[omit+"-vs-"+name] = gap
    # In the half disk with velocity along +x, transform t to t-v.r.
    # Sup over velocities of v.(late-early) is |dy| since dx is negative.
    limits = []
    for earlier, later in product("AD", "BC"):
        x, y = stations[earlier]
        u, v = stations[later]
        valid &= x > u
        limits.append(EARLY-2*error-abs(v-y))
    limits.append(LATE-EARLY-2*error-abs(stations["B"][1]-stations["C"][1]))
    return dict(width=width, error=str(error), time_gap=str(min(limits)),
                receipts={k: str(v) for k, v in receipts.items()},
                cone_gap_squared=str(min(receipts.values())),
                all_strict=valid and min(limits) > 0)


def challenges(vx, vy, orientation=1, error=.18):
    """Direct projection, including the two possible extreme assignments of the slots."""
    x = 6*orientation
    last = max(error-vx*x-vy, error-vx*x)
    b, c = 1.4-error-vy, 1.4-error
    gap = min(b-last, c-last, 2.8-error-vy-(1.4+error),
              2.8-error-(1.4+error-vy))
    return dict(gap=gap, valid=gap > 0)


def rotations(sign):
    # Check every corner independently by the forward and backward light travel times.
    smallest = float("inf")
    cases = 0
    for t, d, b, c in product((-.18, .18), (-.18, .18), (1.22, 2.98), (1.22, 2.98)):
        arrivals = [(6*sign, 1, t), (6*sign, 0, d), (0, 1, b), (0, 0, c)]
        for omitted, y in ((1, 4), (0, -3)):
            for idx, (x, h, start) in enumerate(arrivals):
                ahead = 7-start-hypot(x, y-h)
                smallest = min(smallest, -ahead if omitted == idx else ahead)
                cases += 1
    # A two-dimensional projection suffices even for a normal velocity component.
    minimum = float("inf")
    failures = unflipped = 0
    angles = np.linspace(-np.pi/2, np.pi/2, 4097)
    speeds = (0., .1, .5, .99, 1-1.e-12)
    for angle, speed in product(angles, speeds):
        vx, vy = float(sign*speed*np.cos(angle)), float(speed*np.sin(angle))
        trial = challenges(vx, vy, sign)
        minimum = min(minimum, trial["gap"])
        failures += not trial["valid"]
        unflipped += not challenges(vx, vy)["valid"]
    return dict(boosts=len(angles)*len(speeds), failed=failures, fixed_failed=unflipped,
                order_margin=minimum, intervals=cases, arrival_margin=smallest)


def evidence():
    rows = []
    for result in rate.screen():
        item = rate.all_rotations(result["win"], 2)
        rows.append(dict(visibility=result["visibility"], square_total=result["all"]["total"],
                         **item))
    return rows


def probe(part):
    if part in ("positive", "negative"):
        return rotations(1 if part == "positive" else -1)
    if part == "evidence":
        return evidence()
    if part == "edge":
        return [certificate(error=e) for e in (F(19, 100), F(1, 5), F(21, 100))]
    return certificate(width={"cones": 6, "narrow": 5, "wide": 7}[part])


if __name__ == "__main__":
    print(json.dumps({k: probe(k) for k in PARTS}, indent=2))
